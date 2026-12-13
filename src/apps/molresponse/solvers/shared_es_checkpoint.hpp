#pragma once
#include "shared_response_checkpoint.hpp"
#include <madness/misc/misc.h>
#include "es_solver.hpp"

namespace molresponse_v3::response_shared {
inline std::map<it::Metric,std::string> excited_metric_set() {
  return {{it::Metric::bsh_residual,"es-bsh-v1"},{it::Metric::density_change,"es-density-v1"},
          {it::Metric::energy_change,"es-energy-v1"},{it::Metric::kinetic_change,"es-kinetic-v1"}};
}
inline std::map<it::Metric,std::string> excited_metric_labels() {
  auto labels=metric_labels();
  labels[it::Metric::energy_change]="Excitation-energy change (Ha)";
  return labels;
}
inline TaskDefinition excited_task(std::size_t roots) {
  auto ids=excited_metric_set();
  json definitions_es=json::object();
  const auto fd=definitions();
  for(const auto& [metric,id]:ids) {
    auto definition=fd.at(metric_set().at(metric));
    if(metric==it::Metric::energy_change) {
      definition["meaning"]="absolute change of the prepared root excitation energy";
      definition["units"]="hartree";definition["fields"]="prepared root Ritz energy";
    }
    if(metric!=it::Metric::bsh_residual)
      definition["comparison"]="preceding prepared root with unambiguous positive-overlap match; density phase aligned";
    definitions_es[id]=std::move(definition);
  }
  json subjects=json::array();
  for(std::size_t root=0;root<roots;++root) subjects.push_back(make_root_id(static_cast<int>(root)));
  return {{{"subjects",subjects}},ids,definitions_es,
      [](it::Protocol finest) {
        // Excited states also judge the change in excitation energy, and keep
        // the plain rule for every metric. The BSH residual stays required
        // (the legacy rule did not require it). Unwritten targets keep the
        // legacy rule at every level, 5 * max(tau, 100 * finest); the driven
        // states' final default is 100 * finest since step 8.10.
        auto metrics=model(finest);
        for(auto& [metric,definition]:metrics) {
          definition.rule=it::LimitRule::plain;
          if(definition.default_target) definition.default_follows_level=true;
        }
        metrics[it::Metric::energy_change]={it::Support::supported,true,legacy_response_dconv(finest),
                                            it::LimitRule::plain,{},true};
        return metrics;
      },
      [](const json& previous,const json& current) {
        cp::records::refuse_unless(previous.at("layout")==current.at("layout"),
            "unsupported excited checkpoint block layout");
      },"excited states",excited_metric_labels()};
}

// The set of excited-state roots of one model, solved together, is one node:
// <run>/states/response/excited-<model>/, with description.json, history.jsonl
// and archive/root_<slot> (one native archive per root). Every save replaces
// the whole set.
inline std::filesystem::path excited_folder(const std::string& model) {
  cp::records::require(!model.empty() && model.find_first_not_of(
      "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")==std::string::npos,
      "invalid excited-state model name: "+model);
  return std::filesystem::path("states")/"response"/("excited-"+model);
}

// Fewer roots requested than a set holds (step 6.3): the run uses the lowest
// `count` saved roots by excitation energy; of two equal energies, the one
// saved first. Returns their slots in the saved order. Pure.
inline std::vector<std::size_t> lowest_roots(const json& roots,std::size_t count) {
  std::vector<std::size_t> order(roots.size());
  for(std::size_t slot=0;slot<order.size();++slot) order[slot]=slot;
  std::stable_sort(order.begin(),order.end(),[&](std::size_t a,std::size_t b) {
    return roots[a].at("omega").get<double>()<roots[b].at("omega").get<double>();
  });
  order.resize(std::min(count,order.size()));
  std::sort(order.begin(),order.end());
  return order;
}

// A saved excited-state set as a request for `count` roots sees it: with more
// roots saved, only the lowest `count` (details.roots, n_roots and the
// metrics of those roots); otherwise the set as saved. Each root keeps its
// slot, so the archive files are found where they are. The node itself is not
// changed. Pure.
inline it::NodeDescription roots_in_use(const it::NodeDescription& d,std::size_t count) {
  if(d.kind!="excited_set" || !d.details.contains("roots")) return d;
  const auto& roots=d.details.at("roots");
  if(roots.size()<=count) return d;
  auto view=d;
  json kept=json::array();
  std::set<std::string> ids;
  for(const auto slot:lowest_roots(roots,count)) {
    kept.push_back(roots[slot]);
    ids.insert(roots[slot].at("root_id").get<std::string>());
  }
  json metrics=json::array();
  for(const auto& metric:d.metrics)
    if(!metric.contains("subject") || ids.contains(metric.at("subject").get<std::string>())) metrics.push_back(metric);
  view.details["roots"]=std::move(kept);
  view.details["n_roots"]=count;
  view.metrics=std::move(metrics);
  return view;
}

// The restart decision follows SCFCheckpoint: the stored metrics become
// measured values (stored_metrics) and saved_completion decides reuse. Saved
// roots with other settings (a ground state saved again among them) are only
// a starting guess. More requested roots than saved keep every saved root and
// resume from them. Fewer requested than saved: the lowest by excitation
// energy are used (roots_in_use), and the others stay in the node as they are:
// reused sets are not saved again, and a set continued at its saved level
// carries them unchanged into each save.
class ExcitedSet {
  madness::World& world_;
  std::filesystem::path folder_;
  std::string task_,context_;
  json settings_,lineage_;
  TaskDefinition definition_;
  it::Request request_;
  std::vector<it::Protocol> protocols_;
  it::RestartPlan restart_plan_;
  it::ResolvedSettings settings;
  bool final_level_=true;
  std::optional<it::NodeDescription> saved_;   ///< the node as saved, every root
  std::optional<it::NodeDescription> in_use_;  ///< the roots this request uses
  std::size_t requested_=0;                    ///< the number of roots requested
  std::vector<std::string> subjects_;          ///< the root ids this request expects
  bool reusable_=false,complete_=false,reused_=false;
  std::string start_note_; // why the saved set is not restarted from as it is (start_note)

  [[nodiscard]] it::NodeDescription in_use(const it::NodeDescription& d) const {return roots_in_use(d,requested_);}
  [[nodiscard]] it::IterationMetrics stored(const it::NodeDescription& d) const {
    const auto used=in_use(d);
    return it::stored_metrics(used,{task_,used.protocol,0,context_});
  }
  void read_saved() {
    saved_=madness::read_node(world_,folder_); // collective; a half-present node is an error
    if(saved_) in_use_=in_use(*saved_); else in_use_.reset();
  }
  [[nodiscard]] static std::vector<std::string> saved_subjects(const it::NodeDescription& d) {
    std::vector<std::string> ids;
    for(const auto& root:d.details.at("roots")) ids.push_back(root.at("root_id"));
    return ids;
  }
public:
  ExcitedSet(madness::World& world,const std::filesystem::path& root,const GroundSource& ground,
             std::string task,json scientific_settings,const it::Request& request,
             std::vector<it::Protocol> protocols,TaskDefinition definition,
             it::Verbosity verbosity=it::Verbosity::detail)
      : world_(world),task_(std::move(task)),settings_(std::move(scientific_settings)),
        definition_(std::move(definition)),request_(request),protocols_(std::move(protocols)),
        settings(it::resolve(request,definition_.model(protocols_.back()),protocols_.at(0),
                             protocols_.size()==1,definition_.application)) {
    // The number of roots is not a setting: a saved set with fewer roots is
    // still the same set.
    settings_.erase("n_roots");
    settings_["ground_settings"]=ground.identity.at("settings");
    settings_["ground_saved"]={{"protocol",ground.identity.at("protocol")},{"saved_at",ground.identity.at("saved_at")}};
    context_=json{{"settings",settings_},{"inputs",json::array()}}.dump();
    lineage_={{"ground_state",ground.identity}};
    folder_=std::filesystem::absolute(root)/excited_folder(settings_.at("excited_model"));
    const auto record=cp::records::subjects(definition_.record);
    subjects_.assign(record.begin(),record.end());
    requested_=subjects_.size();
    read_saved();
    std::optional<it::SavedTask> saved;
    if(saved_) {
      const auto& full=*saved_;
      cp::records::refuse_unless(full.kind=="excited_set" && full.details.at("excited_node_version")==1,
          "unsupported excited-state node: "+folder_.string());
      const auto& d=*in_use_;
      cp::records::refuse_unless(madness::scf_model_settings(d.settings.at("ground_settings"))==
                           madness::scf_model_settings(settings_.at("ground_settings")),
          "response ground-state model differs from its saved checkpoint");
      definition_.validate_settings(d.settings,settings_);
      const auto previous=saved_subjects(d);
      const std::size_t held=full.details.at("roots").size();
      // Fewer requested than saved: this request expects the roots it uses.
      if(held>requested_) {
        subjects_=previous;
        if(world_.rank()==0 && it::prints(verbosity,it::needed::restart_summary))
          std::cout<<"Excited states: "<<held<<" roots saved in "<<excited_folder(settings_.at("excited_model")).generic_string()
                   <<", using the lowest "<<requested_<<" by excitation energy; all "<<held<<" stay saved\n";
      }
      const auto wanted=expected().states;
      const std::set<std::string> have(previous.begin(),previous.end()),want(wanted.begin(),wanted.end());
      cp::records::refuse_unless(!previous.empty() && have.size()==previous.size() &&
          std::includes(want.begin(),want.end(),have.begin(),have.end()),
          "the saved excited-state set holds roots that are not requested; use a new output prefix");
      saved=it::SavedTask{};
      saved->metrics=stored(d);
      saved->protocol_complete=d.level_finished;
      saved->updates_at_protocol=d.updates_at_protocol;
      saved->conversion_supported=true;
      saved->bundle_expanded=previous.size()<wanted.size();
      if(d.settings!=settings_) saved->use=it::SavedEvidenceUse::guess_only;
      // Saved roots that started from imported vectors keep naming that source.
      else if(d.lineage.contains("guess")) lineage_["guess"]=d.lineage.at("guess");
    }
    for(const auto& protocol:protocols_) {
      const bool final_level=protocol==protocols_.back();
      const auto resolved=it::resolve(request_,definition_.model(protocols_.back()),protocol,final_level,definition_.application);
      if(final_level && world_.rank()==0 && it::prints(verbosity,it::needed::targets_below_floor))
        it::write_targets_below_floor(std::cout,"response",task_,resolved,definition_.labels);
    }
    restart_plan_=it::plan_restart(protocols_,request_,definition_.model(protocols_.back()),expected(),saved);
    if(saved_) {
      const auto& d=*in_use_;
      const std::size_t held=d.details.at("roots").size();
      if(d.settings!=settings_)
        start_note_="only as a guess: "+settings_changed_note(d.settings,settings_);
      else if(restart_plan_.reason=="saved_protocol_not_requested")
        start_note_="only as a guess: it was saved at level "+driven_log::level(d.protocol)+
                    ", which this run does not climb";
      else if(held<requested_)
        start_note_=std::to_string(held)+" of the "+std::to_string(requested_)+
                    " roots; the others start from the guess";
    } else start_note_=no_save_note(world_,folder_,excited_folder(settings_.at("excited_model")).generic_string());
    activate(protocols_.at(restart_plan_.start_protocol));
    reused_=reusable_;
    // The roots not in use stay in the node unchanged. A set that is not
    // reused and is continued at its saved level carries them into each save;
    // one that would move to another level cannot keep them beside roots of a
    // different level, so it is refused before anything is solved.
    if(holds_unused_roots() && !reusable_)
      cp::records::refuse_unless(saved_->protocol==protocols_.back() &&
          protocols_.at(restart_plan_.start_protocol)==saved_->protocol,
          "the lowest "+std::to_string(requested_)+" of the "+std::to_string(saved_->details.at("roots").size())+
          " roots saved in "+excited_folder(settings_.at("excited_model")).generic_string()+
          " need work at another protocol level, which would drop the other saved roots; request all "+
          std::to_string(saved_->details.at("roots").size())+" roots, or use a new output prefix");
    // The launch row, once the saved set is planned and not refused.
    madness::write_launch_header(world_,folder_);
  }
  [[nodiscard]] const it::RestartPlan& plan() const {return restart_plan_;}
  [[nodiscard]] const json& scientific_settings() const {return settings_;}
  void activate(it::Protocol protocol) {
    cp::records::require(std::find(protocols_.begin(),protocols_.end(),protocol)!=protocols_.end(),"unrequested response protocol");
    final_level_=protocol==protocols_.back();
    settings=it::resolve(request_,definition_.model(protocols_.back()),protocol,final_level_,definition_.application);
    reusable_=saved_ && final_level_ && saved_->settings==settings_ && saved_->protocol==protocol &&
        it::saved_completion(settings,expected(),stored(*saved_),true).has_value();
    complete_=reusable_;
  }
  [[nodiscard]] const it::ResolvedSettings& controls() const {return settings;}
  [[nodiscard]] bool final_level() const {return final_level_;}
  [[nodiscard]] it::ExpectedTask expected() const {return {task_,context_,subjects_};}
  /// The saved set holds roots this request does not use (fewer requested).
  [[nodiscard]] bool holds_unused_roots() const {
    return saved_ && saved_->details.at("roots").size()>in_use_->details.at("roots").size();
  }
  /// The saved node `d` of this set as this request sees it (roots_in_use).
  [[nodiscard]] it::NodeDescription roots_in_use_of(const it::NodeDescription& d) const {return in_use(d);}
  [[nodiscard]] it::IterationInfo info() const {return {task_,settings.protocol,0,context_};}
  [[nodiscard]] bool has_saved() const {return saved_.has_value();}
  /// Why the set does not restart from its saved set as it is, for its start
  /// line: only a guess (and why), roots added, or a folder with no save.
  /// Empty otherwise. The same on every rank.
  [[nodiscard]] const std::string& start_note() const {return start_note_;}
  [[nodiscard]] bool reusable() const {return reusable_;}
  /// This launch took the saved set as it is: it met the request when the
  /// launch began, so nothing was solved.
  [[nodiscard]] bool reused() const {return reused_;}
  [[nodiscard]] bool complete() const {return complete_;}
  // Whether `d`, a save of this set read now, meets the current request: the
  // judgement activate makes for reuse, from the stored metrics against the
  // current targets. Only a save at the final level, with this set's settings
  // and every requested root, can; nothing in `d` says whether it did.
  [[nodiscard]] bool meets_request(const it::NodeDescription& d) const {
    const auto final=protocols_.back();
    if(d.kind!="excited_set" || d.settings!=settings_ || d.protocol!=final) return false;
    try {
      const auto resolved=it::resolve(request_,definition_.model(protocols_.back()),final,true,definition_.application);
      return it::saved_completion(resolved,expected(),stored(d),true).has_value();
    } catch(const std::exception&) {return false;}
  }
  [[nodiscard]] const TaskDefinition& definition() const {return definition_;}
  // The node folder relative to the run folder, for metadata and results.
  [[nodiscard]] std::string folder() const {return excited_folder(settings_.at("excited_model")).generic_string();}
  // The saved set as this request uses it: with fewer roots requested than
  // saved, only the roots in use.
  [[nodiscard]] const it::NodeDescription& description() const {
    cp::records::require(saved_.has_value(),"no saved excited-state set");
    return *in_use_;
  }
  // The saved measurements as this launch's measured values.
  [[nodiscard]] it::IterationMetrics saved_metrics() const {return stored(description());}
  [[nodiscard]] std::size_t previous_updates() const {
    return saved_ && saved_->protocol==settings.protocol ? saved_->updates_at_protocol : 0;
  }
  void note_guess(const json& source) {lineage_["guess"]=source;}
  // reader(archive folder, description), on every process.
  template<class Reader> auto load(const Reader& reader,bool require_complete=false) {
    cp::records::require(!require_complete || complete_,"property input has not met the current request");
    return reader(it::Node(folder_).archive(),description());
  }
  // One row per decision in the node's history, before any save.
  void record_evaluation(const it::IterationMetrics& metrics,const it::Decision& decision,
                         const std::vector<it::Diagnostic>& diagnostics={}) const {
    cp::detail::on_root(world_,[&] {
      it::append_history(it::Node(folder_).history(),
          it::history_row(metrics,decision,definition_.metric_ids,diagnostics));
      return std::string{};
    });
  }
  // writer(folder) saves root_<slot> for every slot collectively into an empty
  // staging folder; rank 0's one Node::save then replaces the whole set.
  // `facts` are further details about these roots (the seed guard), written in
  // the same save; a later save without them drops them with the roots.
  template<class Writer>
  void publish(const it::IterationMetrics& metrics,const it::Decision& decision,
               const it::Progress& progress,const std::vector<int>& stable_index,const Writer& writer,
               const json& facts=json::object()) {
    cp::records::require(metrics.info==it::IterationInfo{task_,settings.protocol,metrics.info.iteration,context_},
                         "response metrics belong to a different binding or protocol");
    complete_=decision.action==it::Action::complete;
    if(!decision.checkpoint) return;
    cp::records::require(stable_index.size()==metrics.states.size(),"excited bundle identity count differs");
    json roots=json::array();
    for(std::size_t slot=0;slot<stable_index.size();++slot) {
      const auto id=make_root_id(stable_index[slot]);
      const auto root=std::find_if(metrics.states.begin(),metrics.states.end(),[&](const auto& s){return s.id==id;});
      cp::records::require(root!=metrics.states.end(),"excited root has no metrics");
      const auto omega=root->metrics.at(it::Metric::energy_change).evidence.current;
      cp::records::require(omega && madness::is_finite(*omega),"excited root has no finite excitation energy");
      roots.push_back({{"slot",slot},{"root_id",id},{"stable_index",stable_index[slot]},{"omega",*omega}});
    }
    const auto staging=folder_/"archive.staging";
    cp::detail::on_root(world_,[&] {
      std::filesystem::remove_all(staging);
      std::filesystem::create_directories(staging);
      return std::string{};
    });
    writer(staging);
    world_.gop.fence();
    cp::detail::on_root(world_,[&] {
      // The native writer count, from the header of the first shard.
      madness::archive::BinaryFstreamInputArchive header((staging/"root_0.00000").string());
      int writers=0;
      header & writers;
      it::NodeDescription d;
      d.kind="excited_set";
      d.protocol=metrics.info.protocol;
      d.updates_at_protocol=progress.updates_at_protocol;
      d.settings=settings_;
      d.metrics=it::node_metrics(metrics,definition_.metric_ids);
      d.lineage=lineage_;
      d.code_version=madness::info::git_commit();
      d.level_finished=decision.action==it::Action::finish_protocol || decision.action==it::Action::complete;
      // Saved roots this request does not use go into the save unchanged:
      // their archives, energies and metrics as they were (same level only;
      // the constructor refuses anything else).
      if(holds_unused_roots()) {
        cp::records::require(d.protocol==saved_->protocol,"unused saved roots belong to another protocol level");
        std::set<std::string> used;
        for(const auto& root:roots) used.insert(root.at("root_id").get<std::string>());
        const auto previous=it::Node(folder_).archive();
        for(const auto& root:saved_->details.at("roots")) {
          const auto id=root.at("root_id").get<std::string>();
          if(used.contains(id)) continue;
          const std::size_t slot=roots.size();
          const auto from="root_"+std::to_string(root.at("slot").get<std::size_t>())+".";
          for(const auto& file:std::filesystem::directory_iterator(previous)) {
            const auto name=file.path().filename().string();
            if(name.starts_with(from))
              std::filesystem::copy_file(file.path(),staging/("root_"+std::to_string(slot)+"."+name.substr(from.size())));
          }
          auto carried=root;
          carried["slot"]=slot;
          roots.push_back(std::move(carried));
          for(const auto& metric:saved_->metrics)
            if(metric.value("subject",std::string())==id) d.metrics.push_back(metric);
        }
      }
      d.details={{"excited_node_version",1},{"n_roots",roots.size()},{"roots",roots},{"writers",writers}};
      for(const auto& [key,value]:facts.items()) {
        cp::records::require(!d.details.contains(key),"excited-set detail would replace "+key);
        d.details[key]=value;
      }
      it::Node(folder_).save(d,[&](const std::filesystem::path& archive) {
        for(const auto& file:std::filesystem::directory_iterator(staging))
          std::filesystem::rename(file.path(),archive/file.path().filename());
      });
      std::filesystem::remove_all(staging);
      return std::string{};
    });
    read_saved();
  }
};

// Use the existing per-root native serializer, one archive per root slot.
template<class State>
void save_excited_functions(madness::World& world,const State& state,const std::filesystem::path& directory) {
  for(std::size_t slot=0;slot<state.roots.size();++slot)
    state.roots[slot].save(world,madness::native_archive_name((directory/("root_"+std::to_string(slot))).string()),IoBackend::Native);
}

template<class Type,class Shell>
typename ESSolver<Type,Shell>::State load_excited_functions(
    madness::World& world,const std::filesystem::path& directory,
    const it::NodeDescription& description,it::Protocol target) {
  using Solver=ESSolver<Type,Shell>;
  const auto stored=description.protocol;
  const auto& roots=description.details.at("roots");
  cp::records::require(!roots.empty() && roots.size()==description.details.at("n_roots").get<std::size_t>() &&
      description.details.at("writers").get<int>()<=world.size(),"unsupported excited native payload");
  cp::records::require(it::Protocol{madness::FunctionDefaults<3>::get_thresh(),madness::FunctionDefaults<3>::get_k()}==target,
      "prepare excited representation before loading");
  typename Solver::State result;
  result.omega=madness::Tensor<double>(static_cast<long>(roots.size()));
  std::set<int> identities;
  std::set<std::size_t> slots;
  for(std::size_t position=0;position<roots.size();++position) {
    // A root is read from its own slot: a request for fewer roots than saved
    // reads only the roots it uses (roots_in_use).
    const auto& root=roots[position];
    const std::size_t slot=root.at("slot");
    const int index=root.at("stable_index");
    cp::records::require(slots.insert(slot).second && index>=0 && root.at("root_id")==make_root_id(index) &&
        identities.insert(index).second,"unsupported excited native payload");
    const double omega=root.at("omega");
    cp::records::require(madness::is_finite(omega),"excited checkpoint has no finite root energy");
    typename Solver::Storage functions;
    {
      struct Restore {
        it::Protocol target;
        ~Restore(){madness::FunctionDefaults<3>::set_k(target.k);madness::FunctionDefaults<3>::set_thresh(target.thresh);}
      } restore{target};
      madness::FunctionDefaults<3>::set_k(stored.k);madness::FunctionDefaults<3>::set_thresh(stored.thresh);
      functions=Solver::Storage::load(world,madness::native_archive_name((directory/("root_"+std::to_string(slot))).string()),IoBackend::Native);
    }
    for(auto* block:functions.blocks()) {
      for(auto& function:*block) {
        cp::records::require(function.k()==stored.k,"excited archive polynomial order differs");
        if(stored.k!=target.k) function=madness::project(function,target.k,target.thresh,false);
      }
      madness::set_thresh(world,*block,target.thresh);
      if(stored!=target) madness::truncate(world,*block,target.thresh);
    }
    result.roots.push_back(std::move(functions));result.stable_index.push_back(index);
    result.omega(static_cast<long>(position))=omega;
  }
  world.gop.fence();
  return result;
}
} // namespace molresponse_v3::response_shared
