// Copyright (C) 2022  The Kofola Authors
//
// This file is a part of kofola, a tool for complementation of omega automata.
//
// cola is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.

// cola is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.

// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

// kofola
#include <memory>
#include "util/helpers.hpp"
#include "complement/complement_tela.hpp"
#include "inclusion/emptiness_check.hpp"
#include "util/util.hpp"
#include "inclusion/inclusion_check.hpp"
#include "version.hpp"
#include "complement/elevatorization.hpp"
#include "determinization/determinize_tela.hpp"

// standard library headers
#include <unistd.h>
#include <ctime>
#include <string>

// spot
#include <spot/parseaut/public.hh>
#include <spot/misc/version.hh>

// Args.hxx - suppress warnings from vendored 3rdparty header
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Weffc++"
#pragma GCC diagnostic ignored "-Wctor-dtor-privacy"
#include "../3rdparty/args.hxx"
#pragma GCC diagnostic pop

#include <chrono>
#include <iomanip>

void output_scc_info(spot::twa_graph_ptr aut)
{
  // strengther
  spot::scc_info si(aut, spot::scc_info_options::ALL);
  unsigned num_iwcs = 0;
  unsigned num_acc_iwcs = 0;
  unsigned num_iwcs_states = 0;
  unsigned num_max_iwcs_states = 0;
  unsigned num_acciwcs_states = 0;
  unsigned num_max_acciwcs_states = 0;
  unsigned num_iadacs = 0;
  unsigned num_iadacs_states = 0;
  unsigned num_max_iadacs_states = 0;
  unsigned num_dacs = 0;
  unsigned num_dacs_states = 0;
  unsigned num_max_dacs_states = 0;
  unsigned num_nacs = 0;
  unsigned num_nacs_states = 0;
  unsigned num_max_nacs_states = 0;

  std::string types = helpers::get_scc_types(si);
  for (unsigned sc = 0; sc < si.scc_count(); sc++)
  {
    unsigned num = si.states_of(sc).size();
    if (helpers::is_weakscc(types, sc))
    {
      num_iwcs_states += num;
      num_iwcs++;
      num_max_iwcs_states = std::max(num_max_iwcs_states, num);
    }
    if (helpers::is_accepting_weakscc(types, sc))
    {
      num_acciwcs_states += num;
      num_acc_iwcs++;
      num_max_acciwcs_states = std::max(num_max_acciwcs_states, num);
    }

	if (!helpers::is_accepting_scc(types, sc))
	{
		continue;
	}

	// Keep category checks in the same order as complement partitioning.
	if (helpers::is_accepting_weakscc(types, sc))
	{
		continue;
	}
	if (helpers::is_accepting_initial_almost_detscc(types, sc))
	{
		num_iadacs_states += num;
		num_iadacs++;
		num_max_iadacs_states = std::max(num_max_iadacs_states, num);
		continue;
	}
	if (helpers::is_accepting_detscc(types, sc))
    {
      num_dacs_states += num;
      num_dacs++;
      num_max_dacs_states = std::max(num_max_dacs_states, num);
			continue;
    }
    if (helpers::is_accepting_nondetscc(types, sc))
    {
      num_nacs_states += num;
      num_nacs++;
      num_max_nacs_states = std::max(num_max_nacs_states, num);
			continue;
    }

	throw std::runtime_error("Invalid accepting SCC on the input");
  }
  std::cout << "Number of IWCs: " << num_iwcs << " with " << num_iwcs_states << " states, in which max IWC with " << num_max_iwcs_states << " states\n";
  std::cout << "Number of ACC_IWCs: " << num_acc_iwcs << " with " << num_acciwcs_states << " states, in which max IWC with " << num_max_acciwcs_states << " states\n";
  std::cout << "Number of IADACs: " << num_iadacs << " with " << num_iadacs_states << " states, in which max IADAC with " << num_max_iadacs_states << " states\n";
  std::cout << "Number of DACs: " << num_dacs << " with " << num_dacs_states << " states, in which max DAC with " << num_max_dacs_states << " states\n";
  std::cout << "Number of NACs: " << num_nacs << " with " << num_nacs_states << " states, in which max NAC with " << num_max_nacs_states << " states\n";
}

namespace
{ // {{{

void print_version()
{
	std::cout << "kofola build hashcode " << KOFOLA_GIT_HASH << "\n";
	exit(EXIT_SUCCESS);
}

void print_version_long()
{
	std::cout << "kofola build hashcode " << KOFOLA_GIT_HASH << "\n";
	std::cout << "Copyright (C) 2022  The Kofola Authors\n";
	std::cout << "This is free software: you are free to change and redistribute it.\n";
	std::cout << "There is NO WARRANTY, to the extent permitted by law.\n";
	exit(EXIT_SUCCESS);
}





/**
 * process command line arguments
 * @param[in]  argc  Number of arguments
 * @param[in]  argv  Array of arguments
 * @param[out] params  Output structure with arguments
 * @returns  EXIT_SUCCESS  iff successful  */
int process_args(int argc, char *argv[], kofola::options* params)
{ // {{{
	assert(nullptr !=params);

	args::ArgumentParser parser("kofola: Modular complementation and inclusion checking of omega-automata.");
	args::CompletionFlag completion(parser, {"complete"});

	// inputs
	args::Group input_group(parser, "Input:");
	args::PositionalList<std::string> filenames(input_group, "FILENAME",
	                                            "files with input omega automata "
	                                            "(in the HOA format or other formats that Spot can process)");

	// output form
	args::Group output_type_group(parser, "Output automaton type:", args::Group::Validators::AtMostOne);
	args::Flag buchi_flag(output_type_group, "buchi", "transition-based Buchi automaton", {'b', "buchi", "tba"});
	args::Flag tgba_flag(output_type_group, "tgba", "transition-based generalized Buchi automaton", {"tgba"});
	args::Flag tela_flag(output_type_group, "tela", "transition-based Emerson-Lei automaton", {"tela"});

	// command
	args::Group operation_group(parser, "Operation:", args::Group::Validators::AtMostOne);
	args::Flag complement_flag(operation_group, "complement", "complement the inputs (default)", {"complement"});
	args::Flag det_flag(operation_group, "det", "determinize the inputs", {"det"});
	args::Flag type_flag(operation_group, "type", "print out types of the inputs", {"type"});
	args::Flag scc_types_flag(operation_group, "scc-types", "print out types of SCCs in the inputs", {"scc-types"});
	args::ActionFlag version_flag(operation_group, "version", "print program version", {"version"}, print_version);
	args::ActionFlag version_long_flag(operation_group, "version-long", "print program version (long)", {"version-long"}, print_version_long);
	args::HelpFlag help_flag(operation_group, "help", "display this help menu", {'h', "help"});
    args::Flag inclusion_flag(operation_group, "inclusion", "checks inclusion between the given 2 automata (HOA format) on input in order as given on cmd line", {"inclusion"});
    args::Flag to_elev_flag(operation_group, "elevatorization", "transform to elevator automaton", {"to-elevator"});

	// miscellaneous flags
	args::Group misc_group(parser, "Miscellaneous options:");
	args::Flag debug_flag(misc_group, "debug", "output debugging information", {'d', "debug"});
	args::ValueFlag<std::string> params_flag(misc_group, "params",
	                                         "string with ';'-separated parameters of the form 'key=value' "
	                                         "(or just 'key' for yes/no flags), e.g. for inclusion, "
	                                         "'early_sim=yes;early_plus_sim=yes;dir_sim=yes;gfee=yes;'",
	                                         {"params"});

    try {
		parser.ParseCLI(argc, argv);
	}
	catch (const args::Completion& e) {
		std::cout << e.what();
		return EXIT_SUCCESS;
	}
	catch (const args::Help&) {
		std::cout << parser;
		return EXIT_SUCCESS;
	}
	catch (const args::ValidationError& e) {
		std::cerr << e.what() << std::endl;
		std::cerr << parser;
		return EXIT_FAILURE;
	}
	catch (const args::ParseError& e) {
		std::cerr << e.what() << std::endl;
		std::cerr << parser;
		return EXIT_FAILURE;
	}

	if (!filenames) { // no filename
		if (isatty(STDIN_FILENO)) { // stdin is terminal
			std::cerr << "kofola: No automaton to process? Run 'kofola --help' for more help.\n";
			std::cerr << "Use 'kofola -' to force reading automata from the standard input.\n";
			return EXIT_FAILURE;
		} else { // stdin is e.g. piped
			params->filenames.emplace_back("-");  // "-" denotes stdin
		}
	} else {
		params->filenames = filenames.Get();
	}

	if (type_flag) {
		params->operation = "type";
	} else if (det_flag) {
		params->operation = "determinize";
	} else if (scc_types_flag) {
		params->operation = "scc-types";
	} else if (help_flag) {
		params->operation = "help";
    } else if (inclusion_flag) {
        params->operation = "inclusion";
	} else if (to_elev_flag) {
		params->operation = "elevatorization";
    } else { // default
		params->operation = "complement";
	}

	if (buchi_flag) {
		params->output_type = "buchi";
	} else if (tgba_flag) {
		params->output_type = "tgba";
	} else { // default
		params->output_type = "tela";
	}

	if (debug_flag) {
		kofola::LOG_VERBOSITY = 42;
	}

	if (params_flag) {
		try {
			params->params = kofola::parse_params(params_flag.Get());
		} catch (const std::runtime_error& ex) {
			std::cerr << "Error: invalid --params: " << ex.what() << "\n";
			return EXIT_FAILURE;
		}
	}

	return EXIT_SUCCESS;
} // process_args() }}}

} // anonymous namespace }}}


/// entry point
int main(int argc, char *argv[])
{ // {{{
	// with --inclusion, exit code 1 means "Inclusion does not hold!", so
	// errors exit 2 there; decided before parsing, which may itself fail
	const int error_code = kofola::error_exit_code(argc, argv);

	kofola::options options;
	int rv = process_args(argc, argv, &options);
	if (EXIT_SUCCESS != rv) { return error_code; }
	kofola::OPTIONS = options;   // set the global variable

	if(kofola::OPTIONS.params.count("merge_iwa") == 0) kofola::OPTIONS.params["merge_iwa"] = "yes";
	// Determinization keeps every DAC in its own partition: the DAC algorithm needs
	// one block of colours per potentially live run, i.e. per state of the partition,
	// so a merged partition burns Spot's (very limited) colour budget for nothing.
	if(kofola::OPTIONS.params.count("merge_det") == 0)
		kofola::OPTIONS.params["merge_det"] = (options.operation == "determinize") ? "no" : "yes";
	if(kofola::OPTIONS.params.count("tela") != 0 && kofola::OPTIONS.params["tela"] == "yes") {
		// Default: dnf-tela for TELA complementation
		if(kofola::OPTIONS.params.count("tela_det_alg") == 0) kofola::OPTIONS.params["tela_det_alg"] = "dnf-tela";
	}
	// Default: enable simulation-based macrostate pruning unless user specified otherwise.
	// (May be internally turned off for very large automata in the construction code.)
	if(options.operation != "inclusion" && kofola::OPTIONS.params.count("sim-ms-prune") == 0) kofola::OPTIONS.params["sim-ms-prune"] = "yes";

	try {
		kofola::check_nac_alg(kofola::OPTIONS.params);
	} catch (const std::runtime_error& ex) {
		std::cerr << "Error: " << ex.what() << "\n";
		return error_code;
	}

	DEBUG_PRINT_LN("filenames: " + std::to_string(options.filenames));
	DEBUG_PRINT_LN("operation: " + std::to_string(options.operation));
	DEBUG_PRINT_LN("params: " + std::to_string(options.params));

	auto dict = spot::make_bdd_dict();

    if(options.operation == "inclusion") {
		// default params for efficient inclusion test
		if(kofola::OPTIONS.params.count("preproc_incl_B") == 0) kofola::OPTIONS.params["preproc_incl_B"] = "low";
		// default algorithm for nondeterministic accepting components in inclusion
		if(kofola::OPTIONS.params.count("nac-alg") == 0) kofola::OPTIONS.params["nac-alg"] = "subs_tup";

        // exit codes: 0 = inclusion holds, 1 = it does not, 2 = error
        if (options.filenames.size() != 1 && options.filenames.size() != 2) {
            std::cerr << "Error: --inclusion expects two automata: either in two "
                "files, or one after the other in one file (or stdin)\n";
            return 2;
        }

        try {
            // A is the first automaton, B the second one (from the second
            // file, or from the same file/stream after A)
            spot::automaton_stream_parser parser_A(options.filenames.front());
            std::unique_ptr<spot::automaton_stream_parser> parser_B_own;
            spot::automaton_stream_parser* parser_B = &parser_A;
            if (options.filenames.size() == 2) {
                parser_B_own = std::make_unique<spot::automaton_stream_parser>(options.filenames[1]);
                parser_B = parser_B_own.get();
            }

            auto parse_one = [&dict](spot::automaton_stream_parser& parser,
                                     const std::string& what) -> spot::twa_graph_ptr {
                spot::parsed_aut_ptr parsed = parser.parse(dict);
                if (parsed->format_errors(std::cerr)) { return nullptr; }
                if (parsed->aborted) {   // Spot returns the part read before --ABORT--
                    std::cerr << "Error: the automaton for " << what
                              << " is aborted (--ABORT--)\n";
                    return nullptr;
                }
                if (!parsed->aut) {
                    std::cerr << "Error: no automaton found for " << what << "\n";
                }
                return parsed->aut;
            };

            spot::twa_graph_ptr aut_A = parse_one(parser_A, "A (" + options.filenames.front() + ")");
            if (!aut_A) { return 2; }
            spot::twa_graph_ptr aut_B = parse_one(*parser_B, (options.filenames.size() == 2) ?
                "B (" + options.filenames.back() + ")" :
                "B after A in " + options.filenames.front() + " (give A and B in two files, or both in one)");
            if (!aut_B) { return 2; }

            kofola::inclusion_check inclusion_checker(aut_A, aut_B);
            bool kofola_res = inclusion_checker.inclusion();
			if(kofola_res) {
				printf("Inclusion holds!\n");
				return 0;
			}
			else {
				printf("Inclusion does not hold!\n");
				return 1;
			}
        }
        catch (const std::exception& ex) {
            std::cerr << "Error: " << ex.what() << "\n";
            return 2;
        }

        return EXIT_SUCCESS;
    }

	for (const std::string& input_filename : options.filenames) {
		spot::parsed_aut_ptr parsed_aut = nullptr;
		try {
			spot::automaton_stream_parser parser(input_filename);

			while (true) { // keep reading from the file as long as possible
				parsed_aut = parser.parse(dict);
				if (parsed_aut->format_errors(std::cerr)) { return EXIT_FAILURE; }
				if (parsed_aut->aborted) {   // Spot returns the part read before --ABORT--
					std::cerr << "Error: an automaton in " << input_filename
					          << " is aborted (--ABORT--)\n";
					return EXIT_FAILURE;
				}

				// input automaton
				spot::twa_graph_ptr aut = parsed_aut->aut;
				if (!aut) { break; }

				if (options.operation == "complement") {
					//clock_t c_start = clock();
					spot::twa_graph_ptr result = kofola::complement_tela(aut);
					//clock_t c_end = clock();
					//auto duration = (c_end - c_start) / CLOCKS_PER_SEC;

					spot::print_hoa(std::cout, result);
					std::cout << "\n";
				} else if (options.operation == "type") {
					output_scc_info(aut);
				} else if (options.operation == "determinize") {
					spot::twa_graph_ptr result = kofola::determinize_tela(aut);

					spot::print_hoa(std::cout, result);
					std::cout << "\n";
				} else if (options.operation == "scc-types") {
					spot::scc_info si(aut, spot::scc_info_options::ALL);
					std::string scc_types = helpers::get_scc_types(si);
					helpers::print_scc_types(scc_types, si);
				} else if (options.operation == "elevatorization") {
					kofola::Elevatorization elev(aut);
					spot::twa_graph_ptr result = elev.elevatorize();

					spot::print_hoa(std::cout, result);
					std::cout << "\n";
				} else {
					throw std::runtime_error("invalid operation: " + options.operation);
				}
			}
		}
		catch (const std::exception& ex) {
			std::cerr << "Error: " << ex.what() << "\n";
			return EXIT_FAILURE;
		}
	}

	return EXIT_SUCCESS;
} // main() }}}
