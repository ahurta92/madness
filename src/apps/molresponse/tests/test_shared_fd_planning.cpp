#include "../solvers/shared_response_checkpoint.hpp"
#include <madness/chem/LadderPlanner.h>
#include "../solvers/shared_response_input.hpp"
#include <cmath>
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
  // Unwritten targets follow the legacy rule, 5 * max(tau, 100 * finest):
  // a single [1e-4] level gives d = 1e-2, hence 5e-2.
  const auto close=[](double a,double b) {return std::abs(a-b)<=1e-15*b;};
  require(default_controls.criteria.size()==2 && default_controls.not_applicable.empty());
  require(close(default_controls.criteria[0].effective,5e-2) && close(default_controls.criteria[1].effective,5e-2));
  {
    // [1e-4, 1e-6]: d = 1e-4, 5e-4 at both levels. [1e-4, 1e-6, 1e-8]: d = 1e-6,
    // 5e-4 at 1e-4 and 5e-6 at 1e-6 and 1e-8. Both metrics, every level.
    const std::vector<std::pair<std::vector<it::Protocol>,std::vector<double>>> cases{
        {{{1e-4,6},{1e-6,8}},{5e-4,5e-4}},
        {{{1e-4,6},{1e-6,8},{1e-8,10}},{5e-4,5e-6,5e-6}}};
    for(const auto& [ladder,want]:cases)
      for(std::size_t i=0;i<ladder.size();++i) {
        const auto s=it::resolve({},molresponse_v3::response_shared::model(ladder.back()),ladder[i],i+1==ladder.size());
        require(s.criteria.size()==2 && close(s.criteria[0].effective,want[i]) && close(s.criteria[1].effective,want[i]));
        require(s.criteria[0].rule==it::LimitRule::scaled); // relative coefficient: the same target
      }
    // A written target is judged as written.
    it::Request one; one.targets[it::Metric::bsh_residual]=1e-7;
    const std::vector<it::Protocol> fine{{1e-4,6},{1e-6,8},{1e-8,10}};
    const auto end=it::resolve(one,molresponse_v3::response_shared::model(fine.back()),fine.back(),true);
    require(end.criteria[0].effective==1e-7 && close(end.criteria[1].effective,5e-6));
    const auto mid=it::resolve(one,molresponse_v3::response_shared::model(fine.back()),fine.front(),false);
    require(close(mid.criteria[0].effective,5e-4));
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
