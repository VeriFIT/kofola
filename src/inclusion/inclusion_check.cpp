/**
 * @file inclusion_check.cpp
 * @author Ondrej Alexaj (xalexa09@stud.fit.vutbr.cz)
 * @brief implementation of on the fly inclusion checking
 * @version 0.1
 * @date 2024-05-03
 * 
 * 
 */

// kofola
#include "inclusion_check.hpp"
#include "emptiness_check.hpp"
#include "../util/helpers.hpp"
#include "../complement/complement_tela.hpp"
#include "../util/util.hpp"
#include "../complement/decomposer.hpp"
#include "../complement/complement_sync.hpp"

// spot
#include <spot/twaalgos/postproc.hh>
#include <spot/twaalgos/product.hh>
#include <spot/twaalgos/complete.hh>
#include <spot/twaalgos/isdet.hh>
#include <spot/twaalgos/emptiness.hh>
#include <spot/twaalgos/remfin.hh>
#include <spot/twaalgos/split.hh>

namespace kofola {
    bool operator<(const inclusion_mstate& lhs,
                   const inclusion_mstate& rhs) {
            return lhs.lt(rhs);
    }

    inclusion_check::inclusion_check(const spot::twa_graph_ptr &aut_A, const spot::twa_graph_ptr &aut_B)
        : aut_A_input_(aut_A),
            aut_B_input_(aut_B),
            preprocessed_orig_aut_B_(nullptr),
            intersect_states_(),
            compl_state_storage_(),
            init_states_(),
            aut_A_(init_aut_A(aut_A)),
            support_(aut_A_->num_states()),
            compat_(aut_A_->num_states()),
            aut_B_compl_(init_compl_aut_b(aut_B)),
            acc_cond_(),
            first_col_to_use_(0),
            infs_from_compl_(),
            dir_simul_()
        {
            // Heavy work from the original constructor body is deferred to setup_for_inclusion(),
            // which is invoked at the start of inclusion().
        }

    void inclusion_check::setup_for_inclusion() {
        if (initialized_) return;

        symbols_from_A(aut_A_);

        unsigned init_A = aut_A_->get_init_state_number();

        DEBUG_PRINT_LN("selecting algorithms");
        // creates a vector of algorithms, for every SCC of aut one
        aut_B_compl_->select_algorithms();
        DEBUG_PRINT_LN("algorithms selected");

        if(kofola::OPTIONS.params.count("dir_sim") != 0 && kofola::OPTIONS.params["dir_sim"] == "yes")
            compute_simulation(aut_A_, aut_B_compl_->get_aut());

        // store initial uberstates
        auto init_vec{aut_B_compl_->get_initial_uberstates()};
        for (unsigned state: init_vec) {
            auto uberstate = aut_B_compl_->num_to_uberstate(state);
            auto B_reach_set = uberstate.get_reach_set();
            std::set<unsigned> A_B_intersect;

            if(dir_simul_.count(init_A)) {
                set_intersection(dir_simul_[init_A].begin(), dir_simul_[init_A].end(), B_reach_set.begin(), B_reach_set.end(),
                            std::inserter(A_B_intersect, A_B_intersect.begin()));
            }
            if(A_B_intersect.empty()) {
                auto ptr = std::make_shared<inclusion_mstate>();
                ptr->state_ = {init_A, state};

                init_states_.emplace_back(std::move(ptr));
                intersect_states_.insert({{init_A, state},
                                        {}});
            }
        }

        // accepting condition: (acc of complement | Inf(sink colour)) & Inf(the first colour unused by aut_B_compl)
        // (the sink of the complement is accepting; marking its edges with
        // all Inf colours of the complement would not satisfy conditions
        // containing Fin or several sets per partition)
        infs_from_compl_ = (aut_B_compl_->set_acc_cond());
        first_col_to_use_ = aut_B_compl_->get_num_colours();
        acc_cond_ = aut_B_compl_->get_final_acc_code();
        acc_cond_ |= spot::acc_cond::acc_code::inf({helpers::tnba_complement::get_sink_colour()});
        acc_cond_ &= spot::acc_cond::acc_code::inf({first_col_to_use_});

        initialized_ = true;
    }

    spot::twa_graph_ptr inclusion_check::init_aut_A(const spot::twa_graph_ptr &aut_A) {
        spot::twa_graph_ptr res = aut_A;
        if(kofola::OPTIONS.params.count("preproc_incl_A") != 0 && kofola::OPTIONS.params["preproc_incl_A"] == "high") {
            spot::postprocessor p;
            p.set_type(spot::postprocessor::Buchi);
            p.set_level(spot::postprocessor::High);
            res = p.run(aut_A);
        }
        else if(kofola::OPTIONS.params.count("preproc_incl_A") != 0 && kofola::OPTIONS.params["preproc_incl_A"] == "medium") {
            spot::postprocessor p;
            p.set_type(spot::postprocessor::Buchi);
            p.set_level(spot::postprocessor::Medium);
            res = p.run(aut_A);
        }
        else if(kofola::OPTIONS.params.count("preproc_incl_A") != 0 && kofola::OPTIONS.params["preproc_incl_A"] == "low") {
            spot::postprocessor p;
            p.set_type(spot::postprocessor::Buchi);
            p.set_level(spot::postprocessor::Low);
            res = p.run(aut_A);
        }

        // The product construction treats any non-empty mark on an edge of A
        // as Büchi-accepting, so A must have exactly the Büchi condition Inf(0).
        // Convert it if no preprocessing did so (e.g. acceptance 't', Fin,
        // generalized Büchi, parity, ...).
        if(!res->acc().is_buchi()) {
            spot::postprocessor p;
            p.set_type(spot::postprocessor::Buchi);
            p.set_level(spot::postprocessor::Low);
            res = p.run(res);
        }
        assert(res->acc().is_buchi());

        return res;
    }

    std::unique_ptr<helpers::tnba_complement> inclusion_check::init_compl_aut_b(const spot::twa_graph_ptr &aut_B) {
        // The inclusion check needs the acceptance condition of the complement
        // before exploring it; the determinization-based (Safra) algorithm
        // only knows its colours after the exploration.
        if(kofola::OPTIONS.params.count("nac-alg") != 0 && kofola::OPTIONS.params["nac-alg"] != "subs_tup") {
            throw std::runtime_error("--inclusion supports only nac-alg=subs_tup (got nac-alg=" +
                                     kofola::OPTIONS.params["nac-alg"] + ")");
        }
        spot::twa_graph_ptr aut_to_compl = aut_B;
        if(kofola::OPTIONS.params.count("preproc_incl_B") != 0 && kofola::OPTIONS.params["preproc_incl_B"] == "high") {
            spot::postprocessor p;
            p.set_type(spot::postprocessor::Buchi);
            p.set_level(spot::postprocessor::High);
            aut_to_compl = p.run(aut_B);
        }
        else if(kofola::OPTIONS.params.count("preproc_incl_B") != 0 && kofola::OPTIONS.params["preproc_incl_B"] == "medium") {
            spot::postprocessor p;
            p.set_type(spot::postprocessor::Buchi);
            p.set_level(spot::postprocessor::Medium);
            aut_to_compl = p.run(aut_B);
        }
        else if(kofola::OPTIONS.params.count("preproc_incl_B") != 0 && kofola::OPTIONS.params["preproc_incl_B"] == "low") {
            spot::postprocessor p;
            p.set_type(spot::postprocessor::Buchi);
            p.set_level(spot::postprocessor::Low);
            aut_to_compl = p.run(aut_B);
        }


    kofola::OPTIONS.output_type = "tgba";
    // Build SCC info for the exact automaton we are going to complement.
    // Using a different automaton here (e.g., the un-preprocessed aut_B)
    // leads to mismatched state indices and scc_of() returning (unsigned)-1.
    spot::scc_info si_B(aut_to_compl, spot::scc_info_options::ALL);
    return std::make_unique<helpers::tnba_complement>(aut_to_compl, si_B);
    }

    spot::twa_graph_ptr inclusion_check::aut_union(const spot::const_twa_graph_ptr &aut_A, const spot::twa_graph_ptr &aut_B) {
        auto res = spot::make_twa_graph(aut_A->get_dict());
        res->copy_ap_of(aut_A);
        res->set_acceptance(aut_A->acc());
        offset_ = aut_A->num_states();

        unsigned init_a = 0;
        unsigned init_b = 0;
        unsigned new_st = 0;

        res->copy_state_names_from(aut_A);
        for(unsigned i = 0; i < aut_A->num_states(); i++) {
            new_st = res->new_state();
            if(i == aut_A->get_init_state_number()) {
                init_a = new_st;
            }
            for(const auto& t: aut_A->out(i)) {
                res->new_edge(new_st, t.dst, t.cond, t.acc);
            }
        }

        for(unsigned i = 0; i < aut_B->num_states(); i++) {
            new_st = res->new_state();
            if(i == aut_B->get_init_state_number()) {
                init_b = new_st;
            }
            for(const auto& t: aut_B->out(i)) {
                res->new_edge(new_st, offset_ + t.dst, t.cond, t.acc);
            }
        }

        // creating initial state such that it has transitions to both initial states of A and B respectively
        new_st = res->new_state();
        res->new_edge(new_st, init_a, bdd_true());
        res->new_edge(new_st, init_b, bdd_true());
        res->set_init_state(new_st);
        
        return res;
    }

    void inclusion_check::compute_simulation(const spot::twa_graph_ptr &aut_A, const spot::const_twa_graph_ptr &aut_B) {
        // The marks of both automata are interpreted in one acceptance
        // condition below, which is only meaningful if both are Büchi.
        if(!aut_A->acc().is_buchi() || !aut_B->acc().is_buchi()) {
            return;
        }

        auto uni = aut_union(aut_B, aut_A);   // [states of B, states of A, new init]

        // Asking for the implications makes spot::simulation() do a single
        // pass, so "simulated-states" maps every state of `uni` to its class
        // in the result and implications[class] describes the simulation
        // preorder between classes.  (Without them, Spot may run another
        // pass and return a map indexed by an intermediate automaton.)
        std::vector<bdd> implications;
        auto reduced = spot::simulation(uni, &implications, -1);
        auto x = reduced->get_named_prop<std::vector<unsigned>>("simulated-states");
        if(x == nullptr || x->size() != uni->num_states()) {
            return;
        }
        const auto& orig_to_new = *x;

        for(unsigned i = offset_; i < uni->num_states() - 1; i++) {
            const unsigned ci = orig_to_new[i];
            if(ci == -1U || ci >= implications.size()) continue;
            for(unsigned j = 0; j < offset_; j++) {
                const unsigned cj = orig_to_new[j];
                if(cj == -1U || cj >= implications.size()) continue;
                // state j of B directly simulates state (i - offset_) of A
                if(bdd_implies(implications[ci], implications[cj])) {
                    dir_simul_[i - offset_].emplace_back(j);
                }
            }
        }
    }

    bool inclusion_check::inclusion() {
        // Try simple inclusion test first if second automaton is deterministic
        auto simple_result = inclusion_det_simple(aut_A_input_, aut_B_input_);
        
        if (simple_result == inclusion_result::TRUE) {
            return true;
        } else if (simple_result == inclusion_result::FALSE) {
            return false;
        }
        // If UNKNOWN, fall back to complex algorithm

        // Fall back to complex algorithm for non-deterministic automata
        // Ensure heavy-weight initialization is performed once, here
        setup_for_inclusion();
        emptiness_check emptiness_checker(this);
        auto res = emptiness_checker.empty();
        return res;
    }

    inclusion_result inclusion_check::inclusion_det_simple(const spot::twa_graph_ptr &aut_A, const spot::twa_graph_ptr &aut_B) {
        // Check if the second automaton is deterministic
        if (!spot::is_deterministic(aut_B) || aut_B->ap().size() < 12) {
            return inclusion_result::UNKNOWN; // Cannot use simple method, need to fall back to complex algorithm
        }

        // Make the automaton complete
        auto complete_aut = spot::complete(aut_B);
        // Complement acceptance of B
        complete_aut->set_acceptance(complete_aut->get_acceptance().complement());

        // Convert to a Fin-less automaton (i.e., remove any Fin in acceptance)
        // Prefer the version that returns a new automaton to avoid mutating shared graphs.
        auto finless = spot::remove_fin(complete_aut);

        spot::postprocessor p;
        p.set_type(spot::postprocessor::GeneralizedBuchi);
        p.set_level(spot::postprocessor::Low);
        finless = p.run(finless);

        auto aut_A_red = p.run(aut_A);
        auto res = aut_A_red->intersects(finless);
        return !res ? inclusion_result::TRUE : inclusion_result::FALSE;
    }

    bool inclusion_check::is_accepting(spot::acc_cond::mark_t inf_cond) {
        return acc_cond_.accepting(inf_cond);
    }

    std::vector<std::shared_ptr<inclusion_mstate>> inclusion_check::get_initial_states() {
        std::vector<std::shared_ptr<inclusion_mstate>> base_mstates;

        for (auto& init : init_states_) {
            base_mstates.emplace_back(std::move(init));
        }

        return base_mstates;
    }

    spot::twa_graph_ptr inclusion_check::preprocess(const spot::twa_graph_ptr &aut) {
        spot::twa_graph_ptr aut_reduced = aut;
        std::vector<bdd> implications;

        // make sure the input is a BA
        spot::postprocessor p;
        p.set_type(spot::postprocessor::Buchi);
        p.set_level(spot::postprocessor::High);
        spot::twa_graph_ptr aut_to_compl;
        aut_to_compl = p.run(aut_reduced);

        //spot::print_hoa(std::cerr, aut_to_compl);

        /// complete to avoid sink state in complement
        // spot::complete_here(aut_to_compl);
        spot::complete_here(aut_reduced);

        //spot::print_hoa(std::cerr, aut_to_compl);

        // return aut_to_compl;
        return aut_reduced;
    }

    void inclusion_check::symbols_from_A(const spot::twa_graph_ptr &aut_A) {
        for (unsigned i = 0; i < aut_A->num_states(); ++i) {
            bdd res_support = bddtrue;
            bdd res_compat = bddfalse;
            for (const auto &out: aut_A->out(i)) {
                res_support &= bdd_support(out.cond);
                res_compat |= out.cond;
            }
            support_[i] = res_support;
            compat_[i] = res_compat;
        }
    }

    void inclusion_check::print_mstate(const std::shared_ptr<inclusion_mstate> a) {
        auto casted_a = dynamic_cast<inclusion_mstate*>(a.get());

        std::cout << casted_a->acc_ << "\n";
        std::cout << casted_a->state_.first << ", " << std::to_string(aut_B_compl_->num_to_uberstate(casted_a->state_.second));
        std::cout << std::endl << "==================" << std::endl; 
    }

    bool inclusion_check::subsum_less_early(const std::shared_ptr<inclusion_mstate>& a, const std::shared_ptr<inclusion_mstate>& b) {
        // between states of A only identity
        return (a->state_.first == b->state_.first && aut_B_compl_->subsum_less_early(a->state_.second, b->state_.second));
    }

    bool inclusion_check::subsum_less_early_plus(const std::shared_ptr<inclusion_mstate>& a, const std::shared_ptr<inclusion_mstate>& b) {
        // between states of A only identity
        return (a->state_.first == b->state_.first && aut_B_compl_->subsum_less_early_plus(a->state_.second, b->state_.second));
    }

    helpers::tnba_complement::vec_state_taggedcol inclusion_check::get_successors_compl(unsigned compl_state, const bdd& letter) {
        helpers::tnba_complement::vec_state_taggedcol succs_B;
        
        // no succs yet
        if(compl_state_storage_.count(compl_state) == 0){
            compl_state_storage_.insert({compl_state,{}});
        }

        // find if there are defined
        for(auto &successors: compl_state_storage_[compl_state]) {
            bdd symb = successors.second;
            if(bdd_implies(letter, symb)) {
                succs_B = successors.first;
            }
        }
        // if not computed yet, compute
        if(succs_B.empty()) {
            const helpers::tnba_complement::uberstate &us_B = aut_B_compl_->num_to_uberstate(compl_state);
            succs_B = aut_B_compl_->get_succ_uberstates(us_B, letter);
            compl_state_storage_[compl_state].emplace_back(std::pair(succs_B, letter));
        }
        return succs_B;
    }

    std::vector<std::shared_ptr<inclusion_mstate>> inclusion_check::get_succs(const std::shared_ptr<inclusion_mstate> &src) {
        std::vector<std::shared_ptr<inclusion_mstate>> cartesian_prod;
        std::vector<std::shared_ptr<inclusion_mstate>> result;

        auto casted_src = dynamic_cast<inclusion_mstate*>(src.get());

        // extract A state and compl.B state from intersection macrostate to compute successors
        unsigned state_of_A = casted_src->state_.first;
        unsigned compl_state = casted_src->state_.second;
        auto [support_compl, compat_compl] = aut_B_compl_->uberstate_support(compl_state);

        for(const auto& t : this->aut_A_->out(state_of_A)) {
            bdd all = t.cond;
            if(all == bddfalse) {
                continue;
            }

            std::set<unsigned> succs_A = {t.dst}; 

            while(all != bddfalse) {
                bdd letter = bdd_satoneset(all & compat_compl, support_compl, bddfalse);

                all -= letter;
                helpers::tnba_complement::vec_state_taggedcol succs_B;

                if(letter == bddfalse) {
                    all = bddfalse;
                }
                if(letter == bddfalse && !aut_B_compl_->get_is_sink_created()) {
                    aut_B_compl_->handle_sink_state();
                }

                if((!aut_B_compl_->get_is_sink_created() || compl_state != aut_B_compl_->get_sink_state()) && letter != bddfalse) {
                    succs_B = get_successors_compl(compl_state, letter);
                }
                else {
                    succs_B.push_back({aut_B_compl_->get_sink_state(), {}});
                }
                if(!succs_B.empty()) {
                    cartesian_prod = get_cartesian_prod(succs_A, succs_B, t.cond, static_cast<bool>(t.acc));
                    for (auto& succ : cartesian_prod) {
                        result.emplace_back(std::move(succ));
                    }
                }

            }
        }
        return result;
    }

    std::vector<std::shared_ptr<inclusion_mstate>>
    inclusion_check::get_cartesian_prod(std::set<unsigned> &states_A,
                                        helpers::tnba_complement::vec_state_taggedcol &states_B, const bdd &letter, bool acc_A) {
        std::vector<std::shared_ptr<inclusion_mstate>> cartesian_prod;
        // COMPUTATION OF COLORS IS TAKEN FROM complement_sync.cpp might be better to create method in the complement_sync class

        // TODO the following two lines should not be called everytime this function is called !!!!
        auto vec_acc_cond = aut_B_compl_->get_vec_acc_cond();
        auto part_col_offset = aut_B_compl_->get_part_col_offset();

        for (const auto &state_A: states_A) {
            for (const auto &state_cols: states_B) {
                const unsigned &state_B = state_cols.first;
                auto cols = state_cols.second;
                std::set<unsigned> new_cols;
                bool is_sink = false;

                if(aut_B_compl_->get_is_sink_created() && state_B == aut_B_compl_->get_sink_state()){
                    new_cols = {helpers::tnba_complement::get_sink_colour()};
                    is_sink = true;
                }
                if (acc_A) {
                    new_cols.insert(first_col_to_use_); // accepting mark of A
                }

                for (const std::pair<unsigned, unsigned> &part_col_pair: cols) {
                    const unsigned part_index = part_col_pair.first;
                    const unsigned colour = part_col_pair.second;

                    //else if (UINT_MAX == colour) { // FIXME: this is a special way
                    //    // of dealing with determinization-based (this should set the
                    //    // colour to the maximum colour) - try to make more uniform

                    //    unsigned max_col = vec_acc_cond[part_index].num_sets() - 1;
                    //    new_cols.insert(part_col_offset.at(part_index) + max_col);
                    //}
                    //else { // standard transition
                    unsigned shift = aut_B_compl_->get_alg_vec_mincolour_at_i(
                            part_index); // how much to decrement the colour
                    new_cols.insert(part_col_offset.at(part_index) + colour - shift);
                    //}
                }

                std::set<unsigned> A_B_intersect;
                if(!is_sink) {
                    auto uberstate = aut_B_compl_->num_to_uberstate(state_B);
                    auto B_reach_set = uberstate.get_reach_set(); // (H,(C,S,B),...) -- B_reach_set is H
                    if(dir_simul_.count(state_A)) {
                        set_intersection(dir_simul_[state_A].begin(), dir_simul_[state_A].end(), B_reach_set.begin(), B_reach_set.end(),
                                std::inserter(A_B_intersect, A_B_intersect.begin()));
                    }
                }

                if(A_B_intersect.empty()) {
                    auto succ = std::make_shared<inclusion_mstate>();
                    succ->state_ = std::make_pair(state_A, state_B);
                    spot::acc_cond::mark_t spot_cols(new_cols.begin(), new_cols.end());
                    succ->acc_ = spot_cols;
                    succ->trans_cond_ = letter;
                    cartesian_prod.emplace_back(std::move(succ));

                    //auto it_bool_pair =
                    intersect_states_.insert({{state_A, state_B},
                                              {}});
                }
            }
        }

        return cartesian_prod;
    }
}