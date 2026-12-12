#include "../solvers/shared_response_checkpoint.hpp"
#include "../solvers/shared_es_checkpoint.hpp"
#include <madness/chem/LadderPlanner.h>
#include "../solvers/shared_response_input.hpp"
#include "../solvers/relative_residual.hpp"
#include "../solvers/driven_log.hpp"
#include <cmath>
#include <sstream>
#include <stdexcept>
#include <source_location>

namespace it=madness::iteration;
void require(bool value,std::source_location loc=std::source_location::current()) {if(!value) throw std::runtime_error("FD protocol plan failed at line "+std::to_string(loc.line()));}
int main() {
  ResponseParameters parameters;
  const auto defaults=molresponse_v3::shared_response_request(parameters);
  require(defaults.has_value());
  const auto default_controls=it::resolve(defaults->driven,molresponse_v3::response_shared::model({1e-4,6}),{1e-4,6}, true);
  require(defaults->driven.targets.empty() && defaults->excited.targets.empty());
  // Step 6.4: each solver has its own iteration limit, 25 by default; writing
  // one leaves the other alone, and the dft maxiter no longer reaches either.
  require(defaults->driven.max_updates==25 && defaults->excited.max_updates==25);
  // Step 8.10: a driven state's limit at a level that is not the final one.
  require(defaults->driven_intermediate_max_updates==15);
  {
    ResponseParameters limits;
    limits.set_user_defined_value<size_t>("freq.intermediate_maxiter",4);
    const auto set=molresponse_v3::shared_response_request(limits);
    require(set->driven_intermediate_max_updates==4 && set->driven.max_updates==25);
    bool refused=false;
    try {limits.validate_input_value("freq.intermediate_maxiter","0");} catch(const std::invalid_argument&) {refused=true;}
    require(refused);
  }
  {
    ResponseParameters limits;
    limits.set_user_defined_value<size_t>("freq.maxiter",7);
    const auto one=molresponse_v3::shared_response_request(limits);
    require(one->driven.max_updates==7 && one->excited.max_updates==25);
    limits.set_user_defined_value<size_t>("excited.maxiter",11);
    const auto both=molresponse_v3::shared_response_request(limits);
    require(both->driven.max_updates==7 && both->excited.max_updates==11);
    require(!ResponseParameters::retired_input("excited.maxiter"));
    for(const auto* old:{"maxiter","kain","kain.min_residual","maxrotn"}) {
      const auto message=ResponseParameters::removed_input(old);
      require(message.find("freq.")!=std::string::npos && message.find("excited.")!=std::string::npos);
    }
    require(ResponseParameters::removed_input("kain.min_residual").find("kain_start_residual")!=std::string::npos);
  }
  {
    // Per-solver overrides replace the shared value for that solver only.
    ResponseParameters targets;
    targets.set_user_defined_value<double>("convergence.bsh_residual",5e-4);
    targets.set_user_defined_value<double>("convergence.density_change",5e-4);
    targets.set_user_defined_value<double>("excited.convergence.density_change",1e-4);
    targets.set_user_defined_value<double>("freq.convergence.bsh_residual",2e-4);
    targets.set_user_defined_value<double>("excited.convergence.floor_factor",3.0);
    const auto split=molresponse_v3::shared_response_request(targets);
    require(split->driven.targets.at(it::Metric::bsh_residual)==2e-4 &&
            split->driven.targets.at(it::Metric::density_change)==5e-4);
    require(split->excited.targets.at(it::Metric::bsh_residual)==5e-4 &&
            split->excited.targets.at(it::Metric::density_change)==1e-4);
    require(!split->driven.floor_factor && split->excited.floor_factor==3.0);
    targets.set_user_defined_value<double>("excited.convergence.energy_change",1e-5);
    const auto energy=molresponse_v3::shared_response_request(targets);
    require(energy->excited.targets.at(it::Metric::energy_change)==1e-5 &&
            !energy->driven.targets.contains(it::Metric::energy_change));
    // No override written: both requests carry the shared targets.
    ResponseParameters plain;
    plain.set_user_defined_value<double>("convergence.bsh_residual",5e-4);
    const auto same=molresponse_v3::shared_response_request(plain);
    require(same->driven.targets==same->excited.targets);
    require(ResponseParameters::override_keys("freq").size()==4 && ResponseParameters::override_keys("excited").size()==5);
  }
  // Step 8.10: an unwritten driven target is d = 100 * finest, raised at a
  // level that is not the final one by the floor 5 * tau: a single [1e-4]
  // level gives 1e-2.
  const auto close=[](double a,double b) {return std::abs(a-b)<=1e-15*b;};
  require(default_controls.criteria.size()==2 && default_controls.not_applicable.empty());
  require(close(default_controls.criteria[0].effective,1e-2) && close(default_controls.criteria[1].effective,1e-2));
  {
    // [1e-4, 1e-6]: d = 1e-4: 5e-4 (the floor) at 1e-4, 1e-4 at 1e-6.
    // [1e-4, 1e-6, 1e-8]: d = 1e-6: 5e-4, 5e-6 (floors), then 1e-6.
    const std::vector<std::pair<std::vector<it::Protocol>,std::vector<double>>> cases{
        {{{1e-4,6},{1e-6,8}},{5e-4,1e-4}},
        {{{1e-4,6},{1e-6,8},{1e-8,10}},{5e-4,5e-6,1e-6}}};
    for(const auto& [ladder,want]:cases)
      for(std::size_t i=0;i<ladder.size();++i) {
        const auto s=it::resolve({},molresponse_v3::response_shared::model(ladder.back()),ladder[i],i+1==ladder.size());
        require(s.criteria.size()==2 && close(s.criteria[0].effective,want[i]) && close(s.criteria[1].effective,want[i]));
        // Step 8.10: both plain; the residual is measured relative to the response.
        require(s.criteria[0].rule==it::LimitRule::plain && s.criteria[1].rule==it::LimitRule::plain);
      }
    // A written target is judged as written.
    it::Request one; one.targets[it::Metric::bsh_residual]=1e-7;
    const std::vector<it::Protocol> fine{{1e-4,6},{1e-6,8},{1e-8,10}};
    const auto end=it::resolve(one,molresponse_v3::response_shared::model(fine.back()),fine.back(),true);
    require(end.criteria[0].effective==1e-7 && close(end.criteria[1].effective,1e-6));
    const auto mid=it::resolve(one,molresponse_v3::response_shared::model(fine.back()),fine.front(),false);
    require(close(mid.criteria[0].effective,5e-4));
    // Excited states keep 5 * max(tau, 100 * finest) at every level.
    const std::vector<it::Protocol> two{{1e-4,6},{1e-6,8}};
    const auto excited=molresponse_v3::response_shared::excited_task(2).model(two.back());
    for(const auto& level:two) {
      const auto e=it::resolve({},excited,level,level==two.back());
      for(const auto& c:e.criteria) require(close(c.effective,5e-4));
    }
  }
  {
    // The relative residual (step 8.10): combined residual over combined norm.
    using C=it::ComponentEvidence;
    const auto r=molresponse_v3::relative_residual({C{"x_alpha:0",3e-3,3.0},C{"y_alpha:0",4e-3,4.0}},1e-4);
    require(r.metric.status==it::Availability::measured && !r.no_response);
    require(close(r.combined_residual,5e-3) && close(r.combined_norm,5.0) && close(*r.metric.value,1e-3));
    require(close(*r.metric.evidence.current,5e-3) && close(*r.metric.evidence.current_norm,5.0) &&
            *r.metric.evidence.limiting_id=="y_alpha:0" && r.metric.evidence.components.size()==2);
    const auto [largest,norm]=molresponse_v3::largest_residual_and_norm(r.metric);
    require(largest==4e-3 && norm==4.0);
    // Judged plain: met at 1e-3, unmet just below it.
    const auto controls=[&](double target) {
      it::Request q;q.targets[it::Metric::bsh_residual]=target;q.targets[it::Metric::density_change]=1.0;
      return it::resolve(q,molresponse_v3::response_shared::model({1e-4,6}),{1e-4,6},true);
    };
    const it::IterationInfo info{"t",{1e-4,6},0,"c"};
    const auto check=[&](double target) {
      return it::check_metric(controls(target).criteria[0],r.metric,std::nullopt,info).result;
    };
    require(check(1.0001e-3)==it::CheckResult::met && check(0.9999e-3)==it::CheckResult::unmet);
    // No response: the combined norm below the threshold; the combined
    // residual is the value.
    const auto none=molresponse_v3::relative_residual({C{"x_alpha:0",3e-6,3e-5},C{"x_alpha:1",4e-6,4e-5}},1e-4);
    require(none.no_response && close(*none.metric.value,5e-6));
    // A component without a norm cannot be divided.
    require(molresponse_v3::relative_residual({C{"x_alpha:0",1e-3,std::nullopt}},1e-4).metric.status==it::Availability::invalid);
    // A saved fd-bsh-v1 value is not this measurement: read as unavailable.
    it::NodeDescription d;
    d.metrics=nlohmann::json::array({{{"metric","bsh_residual"},{"subject","response"},{"definition","fd-bsh-v1"},
                            {"status","measured"},{"value",1e-9}},
                           {{"metric","density_change"},{"subject","response"},{"definition","fd-density-v1"},
                            {"status","measured"},{"value",1e-9}}});
    const auto current=molresponse_v3::response_shared::current_definitions(d);
    require(current.metrics[0].at("status")=="unavailable" && current.metrics[0].at("reason")=="earlier_definition" &&
            !current.metrics[0].contains("value") && current.metrics[1].at("status")=="measured");
  }
  {
    // The line log (step 8.10).
    namespace dl=molresponse_v3::driven_log;
    require(dl::short_id("fd:nuc_0_x@f0.00000")=="nuc_0_x" && dl::short_id("fd:dipole_x@f0.10000")=="dipole_x f0.100" && dl::label("dipole_x",0.1)=="dipole_x f0.100" && dl::label("dipole_x",0.0)=="dipole_x");
    require(dl::short_id("vbc:dipole_x__nuc_0_x@f0.00000_f0.00000")=="vbc:dipole_x__nuc_0_x");
    require(dl::group_of_prefix("[g3/6 host] ")==3 && dl::group_of_prefix("")==-1 && dl::subworld_tag(-1)=="" && dl::who("","dipole_x")=="dipole_x");
    require(dl::level({1e-4,6})=="1e-4 k6" && dl::frequency(0.0)=="freq 0");
    dl::Values v;v.bsh=4.9e-4;v.dens=2.3e-4;
    require(dl::iteration_line("g3","nuc_0_x",14,v,16.0,false,"met")==
            "g3 nuc_0_x  it 14  bsh 4.9e-04  dens 2.3e-04     16s  met");
    it::Decision d;d.action=it::Action::finish_protocol;d.reason="iteration_limit";
    require(dl::outcome(d,15)=="next level, at the limit (15)");
    d.action=it::Action::complete;d.reason="final_criteria_met";
    require(dl::outcome(d,25)=="met" && dl::done_line("g3","nuc_0_x",15,241.0,"met")=="done   g3 nuc_0_x  15 its  241s  met");
    // Over all launches, with this launch's count when resumed (step 8.10).
    require(dl::done_line("","nuc_0_x",7,335.0,"met",{},std::size_t(5))=="done   nuc_0_x  7 its (5 this launch)  335s  met");
    {
      std::ostringstream table;
      dl::PassRow row;row.state="dipole_x";row.subworld="-";row.evaluations=12;row.seconds=27.0;row.outcome="next level";
      dl::write_pass_table(table,0,{1e-4,6},86.0,0,std::nullopt,{row});
      require(table.str().find(" sub ")==std::string::npos && table.str().find("no subworlds")!=std::string::npos);
    }
  }
  {
    // Excited states judge the largest residual: no "(relative)" (step 8.10).
    const auto e=it::resolve({},molresponse_v3::response_shared::excited_task(2).model({1e-4,6}),{1e-4,6},true);
    const auto plain=molresponse_v3::driven_log::start_lines("","es:full_n2",std::nullopt,e,"guess",60,true,false);
    const auto driven=molresponse_v3::driven_log::start_lines("","dipole_x",0.0,e,"guess",60,true);
    require(plain[1].find("relative")==std::string::npos && driven[1].find("(relative)")!=std::string::npos);
  }
  require(ResponseParameters::retired_input("dconv"));
  require(ResponseParameters::retired_input("excited.guess_max_iter"));
  it::Request request;
  const std::vector<it::Metric> written{it::Metric::bsh_residual,it::Metric::density_change,it::Metric::kinetic_change};
  for(auto metric:written) request.targets[metric]=1e-8;
  const std::vector<it::Protocol> ladder{{1e-4,6},{1e-6,8}};
  const auto model=molresponse_v3::response_shared::model(ladder.back());
  auto controls=it::resolve(request,model,ladder.front(),false);
  require(controls.criteria.size()==3);
  require(controls.criteria[0].effective==5e-4 && controls.criteria[1].effective==5e-4); // intermediate floor
  require(controls.criteria[2].effective==1e-8 && controls.criteria[2].floor==0.0); // kinetic has no floor
  controls=it::resolve(request,model,ladder.back(),true);
  require(controls.criteria[0].effective==1e-8 && std::abs(controls.criteria[0].floor-5e-6)<1e-20); // final: as written
  it::Request energy=request; energy.targets[it::Metric::energy_change]=1e-6;
  require(it::resolve(energy,model,ladder.back(), true).not_applicable==std::vector<it::Metric>{it::Metric::energy_change});
  it::SavedTask saved;
  saved.metrics.info={"fd",ladder.front(),1,"same_ground"};
  it::StateMetrics metrics;metrics.id="response";
  for(auto metric:written) metrics.metrics[metric]=it::MetricValue::measured(0.0,1.0);
  saved.metrics.states={metrics};saved.conversion_supported=true;
  const it::ExpectedTask expected{"fd","same_ground",{"response"}};
  auto plan=it::plan_restart(ladder,request,model,expected,saved);
  require(plan.start_protocol==0 && plan.action==it::RestartAction::resume);
  saved.protocol_complete=true;
  plan=it::plan_restart(ladder,request,model,expected,saved);
  require(plan.start_protocol==1 && plan.action==it::RestartAction::resume);
  saved.metrics.info.protocol=ladder.back();
  require(it::plan_restart(ladder,request,model,expected,saved).action==it::RestartAction::resume);
  saved.metrics.states[0].comparison=it::Comparison{"fd",ladder.back(),0,"response"};
  plan=it::plan_restart(ladder,request,model,expected,saved);
  require(plan.start_protocol==1 && plan.action==it::RestartAction::reuse);
  saved.metrics.states[0].metrics[it::Metric::bsh_residual]=it::MetricValue::measured(1.0,1.0);
  plan=it::plan_restart(ladder,request,model,expected,saved);
  require(plan.start_protocol==1 && plan.action==it::RestartAction::resume);
}
