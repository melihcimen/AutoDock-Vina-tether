/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

	   http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

   Author: Dr. Oleg Trott <ot14@columbia.edu>, 
		   The Olson Lab,
		   The Scripps Research Institute

*/

#include <iostream>
#include <set>
#include <string>
#include <vector> // ligand paths
#include <exception>
#include "parse_error.h"
#include <boost/program_options.hpp>
#include "vina.h"
#include "utils.h"
#include "scoring_function.h"
#include "prepare_tether.h"
#include "cluster.h"
#include <unordered_map>
#include <chrono>
#include <algorithm>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <boost/filesystem.hpp>

// A --tether_file carries the ENGINE's movable-atom indices, which are a permutation of
// PDBQT line order, so a file written against line numbers silently anchors the wrong
// atoms and the run still succeeds. An anchor sitting far from the atom it names is the
// signature of that mistake. The threshold is a heuristic, not a measured constant: the
// largest legitimate scaffold alignment residual in this project's own prep output is
// about 1.8 A, and the index-permutation mistake recorded in validation/1t46 showed
// 5.7 A, so 3.0 A separates the two without flagging good input.
static const double TETHER_ANCHOR_WARN_A = 3.0;

struct usage_error : public std::runtime_error {
	usage_error(const std::string& message) : std::runtime_error(message) {}
};

struct options_occurrence {
	bool some;
	bool all;
	options_occurrence() : some(false), all(true) {} // convenience
	options_occurrence& operator+=(const options_occurrence& x) {
		some = some || x.some;
		all  = all  && x.all;
		return *this;
	}
};

options_occurrence get_occurrence(boost::program_options::variables_map& vm, boost::program_options::options_description& d) {
	options_occurrence tmp;
	VINA_FOR_IN(i, d.options())
		if(vm.count((*d.options()[i]).long_name()))
			tmp.some = true;
		else
			tmp.all = false;
	return tmp;
}

void check_occurrence(boost::program_options::variables_map& vm, boost::program_options::options_description& d) {
	VINA_FOR_IN(i, d.options()) {
		const std::string& str = (*d.options()[i]).long_name();
		if(!vm.count(str))
			std::cerr << "Required parameter --" << str << " is missing!\n";
	}
}

int main(int argc, char* argv[]) {
	using namespace boost::program_options;
	const std::string git_version = VERSION;
	const std::string version_string = "AutoDock Vina " + git_version;
	const std::string error_message = "\n\n\
Please report bugs through the Issue Tracker on GitHub \n\
(https://github.com/ccsb-scripps/AutoDock-Vina/issues)., so\n\
that this problem can be resolved. The reproducibility of the\n\
error may be vital, so please remember to include the following in\n\
your problem report:\n\
* the EXACT error message,\n\
* your version of the program,\n\
* the type of computer system you are running it on,\n\
* all command line options,\n\
* configuration file (if used),\n\
* ligand file as PDBQT,\n\
* receptor file as PDBQT,\n\
* flexible side chains file as PDBQT (if used),\n\
* output file as PDBQT (if any),\n\
* input (if possible),\n\
* random seed the program used (this is printed when the program starts).\n\
\n\
Thank you!\n";

	const std::string cite_message = "\
#################################################################\n\
# If you used AutoDock Vina in your work, please cite:          #\n\
#                                                               #\n\
# J. Eberhardt, D. Santos-Martins, A. F. Tillack, and S. Forli  #\n\
# AutoDock Vina 1.2.0: New Docking Methods, Expanded Force      #\n\
# Field, and Python Bindings, J. Chem. Inf. Model. (2021)       #\n\
# DOI 10.1021/acs.jcim.1c00203                                  #\n\
#                                                               #\n\
# O. Trott, A. J. Olson,                                        #\n\
# AutoDock Vina: improving the speed and accuracy of docking    #\n\
# with a new scoring function, efficient optimization and       #\n\
# multithreading, J. Comp. Chem. (2010)                         #\n\
# DOI 10.1002/jcc.21334                                         #\n\
#                                                               #\n\
# Please see https://github.com/ccsb-scripps/AutoDock-Vina for  #\n\
# more information.                                             #\n\
#################################################################\n";

	try {
		std::string rigid_name;
		std::string flex_name;
		std::string config_name;
		std::string out_name;
		std::string out_dir;
		std::string out_maps;
		std::vector<std::string> ligand_names;
		std::vector<std::string> batch_ligand_names;
		std::string maps;
		std::string sf_name = "vina";
		double center_x;
		double center_y;
		double center_z;
		double size_x;
		double size_y;
		double size_z;
		int cpu = 0;
		int seed = 0;
		int exhaustiveness = 8;
		int max_evals = 0;
		int verbosity = 1;
		int num_modes = 9;
		double min_rmsd = 1.0;
		double energy_range = 3.0;
		double grid_spacing = 0.375;
		double buffer_size = 4;
		double unbound_energy = NAN;

		// tethering
		int tether_atom = -1;      // -1 means "no tether"
		double tether_x = 0, tether_y = 0, tether_z = 0;
		double tether_k = 5.0;     // default force constant
		double tether_tol = 0.5;   // default (global) tolerance (Angstrom)
		double tether_resolve_tol = 0.3; // coordinate-resolution radius for --tether_reference (default 0.3 = unchanged)
		double tether_ambiguity_tol = 0.5; // second-nearest ambiguity gap for --tether_reference (default 0.5 = unchanged)
		std::string tether_rank;
		std::string tether_file;   // path to multi-atom tether file; empty = not used
		std::string tether_reference; // path to coordinate reference file (indices resolved internally); empty = not used
		// dihedral (torsion-angle) tethering
		std::string dihedral_tether_file;   // path to dihedral tether file; empty = not used
		double dihedral_tether_k = 5.0;      // default force constant (kcal/mol/rad^2)
		double dihedral_tether_tol = 10.0;   // default tolerance (degrees)

		// --prepare_tether (non-docking scaffold-prep mode)
		bool prepare_tether = false;
		std::string pt_ref;             // reference ligand (mol2)
		std::string pt_analog;          // analog ligand (mol2)
		std::string pt_scaffold_mol2;   // scaffold fragment (mol2)
		std::string pt_scaffold_smarts; // scaffold as SMARTS (Stage 2)
		std::string pt_out_ligand;      // aligned analog output (mol2)
		std::string pt_out_ref;         // reference-coordinate output for --tether_reference
		bool pt_strict = false;         // require bond order/aromatic to match during scaffold matching
		double scaffold_min_frac = 0.7; // minimum connected query-atom fraction for partial-scaffold fallback in batch mode

		// --prepare_tether --batch (STEP 3 of the screening pipeline)
		bool pt_batch = false;          // loop the alignment over a multi-mol2 of cluster members
		std::string pt_analogs;         // multi-molecule mol2 of members to align (batch)
		std::string pt_out_dir;         // output directory for <id>.mol2 + <id>_ref.txt (batch)

		// --screen (STEP 5 of the pipeline): grid built ONCE, dock a directory of ligands,
		// pairing each with an optional per-ligand tether reference.
		bool screen = false;
		std::string scr_ligand_dir;   // directory of *.pdbqt ligands to dock
		std::string scr_ref_dir;      // directory of <stem>_ref.txt tether references (optional)
		std::string scr_dihedral_dir; // directory of <stem>.txt dihedral tethers (optional)
		std::string scr_out_table;    // results CSV path

		// --cluster_ligands (STEP 1 of the screening pipeline, non-docking)
		bool cluster_ligands = false;
		std::string cl_database;        // input multi-molecule mol2 database
		std::string cl_out_clusters;    // output clusters.txt
		std::string cl_core_dir;        // optional dir for per-cluster core mol2 files
		int    cl_min_core = 3;
		int    cl_max_core = 64;
		double cl_sim      = 1.0;
		bool   cl_strict   = false;
		bool   cl_rigid_core = false;

		// autodock4.2 weights
		double weight_ad4_vdw   = 0.1662;
		double weight_ad4_hb    = 0.1209;
		double weight_ad4_elec  = 0.1406;
		double weight_ad4_dsolv = 0.1322;
		double weight_ad4_rot   = 0.2983;

		// vina weights
		double weight_gauss1      = -0.035579;
		double weight_gauss2      = -0.005156;
		double weight_repulsion   =  0.840245;
		double weight_hydrophobic = -0.035069;
		double weight_hydrogen    = -0.587439;
		double weight_rot         =  0.05846;

		// vinardo weights
		double weight_vinardo_gauss1 = -0.045;
		double weight_vinardo_repulsion = 0.8;
		double weight_vinardo_hydrophobic = -0.035;
		double weight_vinardo_hydrogen = -0.600;

		// macrocycle closure
		double weight_glue        = 50.000000; // linear attraction

		bool score_only = false;
		bool local_only = false;
		bool no_refine = false;
		bool force_even_voxels = false;
		bool randomize_only = false;
		bool help = false;
		bool help_advanced = false;
		bool version = false; // FIXME
		bool autobox = false;
		variables_map vm;

		positional_options_description positional; // remains empty

		options_description inputs("Input");
		inputs.add_options()
			("receptor", value<std::string>(&rigid_name), "rigid part of the receptor (PDBQT)")
			("flex", value<std::string>(&flex_name), "flexible side chains, if any (PDBQT)")
			("ligand", value< std::vector<std::string> >(&ligand_names)->multitoken(), "ligand (PDBQT)")
			("batch", value< std::vector<std::string> >(&batch_ligand_names)->multitoken(), "batch directory or ligands (PDBQT)")
			("scoring", value<std::string>(&sf_name)->default_value(sf_name), "scoring function (ad4, vina or vinardo)")
		;
		//options_description search_area("Search area (required, except with --score_only)");
		options_description search_area("Search space (required)");
		search_area.add_options()
			("maps", value<std::string>(&maps), "affinity maps for the autodock4.2 (ad4) or vina scoring function")
			("center_x", value<double>(&center_x), "X coordinate of the center (Angstrom)")
			("center_y", value<double>(&center_y), "Y coordinate of the center (Angstrom)")
			("center_z", value<double>(&center_z), "Z coordinate of the center (Angstrom)")
			("size_x", value<double>(&size_x), "size in the X dimension (Angstrom)")
			("size_y", value<double>(&size_y), "size in the Y dimension (Angstrom)")
			("size_z", value<double>(&size_z), "size in the Z dimension (Angstrom)")
			("autobox", bool_switch(&autobox), "set maps dimensions based on input ligand(s) (for --score_only and --local_only)")
		;
		//options_description outputs("Output prefixes (optional - by default, input names are stripped of .pdbqt\nare used as prefixes. _001.pdbqt, _002.pdbqt, etc. are appended to the prefixes to produce the output names");
		options_description outputs("Output (optional)");
		outputs.add_options()
			("out", value<std::string>(&out_name), "output models (PDBQT), the default is chosen based on the ligand file name")
			("dir", value<std::string>(&out_dir), "output directory for batch mode")
			("write_maps", value<std::string>(&out_maps), "output filename (directory + prefix name) for maps. Option --force_even_voxels may be needed to comply with .map format")
		;
		options_description advanced("Advanced options (see the manual)");
		advanced.add_options()
			("score_only",     bool_switch(&score_only),     "score only - search space can be omitted")
			("local_only",     bool_switch(&local_only),     "do local search only")
			("unbound_energy", value<double>(&unbound_energy)->default_value(unbound_energy), "Explicitly set the Unbound System's Energy for --score_only jobs")
			("no_refine", bool_switch(&no_refine),  "when --receptor is provided, do not use explicit receptor atoms (instead of precalculated grids) for: (1) local optimization and scoring after docking, (2) --local_only jobs, and (3) --score_only jobs. With tethers, candidate selection uses the restrained objective; surviving poses are ranked by their reported, penalty-free affinity.")
			("force_even_voxels", bool_switch(&force_even_voxels),  "calculated grid maps will have an even number of voxels (intervals) in each dimension (odd number of grid points)")
			("randomize_only", bool_switch(&randomize_only), "randomize input, attempting to avoid clashes")

			("weight_gauss1", value<double>(&weight_gauss1)->default_value(weight_gauss1),                "gauss_1 weight")
			("weight_gauss2", value<double>(&weight_gauss2)->default_value(weight_gauss2),                "gauss_2 weight")
			("weight_repulsion", value<double>(&weight_repulsion)->default_value(weight_repulsion),       "repulsion weight")
			("weight_hydrophobic", value<double>(&weight_hydrophobic)->default_value(weight_hydrophobic), "hydrophobic weight")
			("weight_hydrogen", value<double>(&weight_hydrogen)->default_value(weight_hydrogen),          "Hydrogen bond weight")
			("weight_rot", value<double>(&weight_rot)->default_value(weight_rot),                         "N_rot weight")

			("weight_vinardo_gauss1", value<double>(&weight_vinardo_gauss1)->default_value(weight_vinardo_gauss1), "Vinardo gauss_1 weight")
			("weight_vinardo_repulsion", value<double>(&weight_vinardo_repulsion)->default_value(weight_vinardo_repulsion), "Vinardo repulsion weight")
			("weight_vinardo_hydrophobic", value<double>(&weight_vinardo_hydrophobic)->default_value(weight_vinardo_hydrophobic), "Vinardo hydrophobic weight")
			("weight_vinardo_hydrogen", value<double>(&weight_vinardo_hydrogen)->default_value(weight_vinardo_hydrogen), "Vinardo Hydrogen bond weight")
			("weight_vinardo_rot", value<double>(&weight_rot)->default_value(weight_rot), "Vinardo N_rot weight")

			("weight_ad4_vdw", value<double>(&weight_ad4_vdw)->default_value(weight_ad4_vdw), "ad4_vdw weight")
			("weight_ad4_hb", value<double>(&weight_ad4_hb)->default_value(weight_ad4_hb), "ad4_hb weight")
			("weight_ad4_elec", value<double>(&weight_ad4_elec)->default_value(weight_ad4_elec), "ad4_elec weight")
			("weight_ad4_dsolv", value<double>(&weight_ad4_dsolv)->default_value(weight_ad4_dsolv), "ad4_dsolv weight")
			("weight_ad4_rot", value<double>(&weight_ad4_rot)->default_value(weight_ad4_rot), "ad4_rot weight")

			("weight_glue", value<double>(&weight_glue)->default_value(weight_glue),                      "macrocycle glue weight")
		;
		options_description misc("Misc (optional)");
		misc.add_options()
			("cpu", value<int>(&cpu)->default_value(0), "the number of CPUs to use (the default is to try to detect the number of CPUs or, failing that, use 1)")
			("seed", value<int>(&seed)->default_value(0), "explicit random seed")
			("exhaustiveness", value<int>(&exhaustiveness)->default_value(8), "exhaustiveness of the global search (roughly proportional to time): 1+")
			("max_evals", value<int>(&max_evals)->default_value(0), "number of evaluations in each MC run (if zero, which is the default, the number of MC steps is based on heuristics)")
			("num_modes", value<int>(&num_modes)->default_value(9), "maximum number of binding modes to generate")
			("min_rmsd", value<double>(&min_rmsd)->default_value(1.0), "minimum RMSD between output poses")
			("energy_range", value<double>(&energy_range)->default_value(3.0), "maximum energy difference between the best binding mode and the worst one displayed (kcal/mol)")
			("spacing", value<double>(&grid_spacing)->default_value(0.375), "grid spacing (Angstrom)")
			("verbosity", value<int>(&verbosity)->default_value(1), "verbosity (0=no output, 1=normal, 2=verbose)")
		;
		options_description tethering("Tethering (optional)");
		tethering.add_options()
			("tether_atom", value<int>(&tether_atom)->default_value(-1), "index of the movable ligand atom to tether (0-based). Omit to disable tethering.")
			("tether_x", value<double>(&tether_x), "reference X coordinate (Angstrom)")
			("tether_y", value<double>(&tether_y), "reference Y coordinate (Angstrom)")
			("tether_z", value<double>(&tether_z), "reference Z coordinate (Angstrom)")
			("tether_k", value<double>(&tether_k)->default_value(5.0), "tether force constant (kcal/mol/Angstrom^2)")
			("tether_tol", value<double>(&tether_tol)->default_value(0.5), "tether tolerance radius (Angstrom); no penalty within this distance. Global default for --tether_reference atoms and single-atom --tether_atom.")
			("tether_file", value<std::string>(&tether_file), "file with multiple tethers, one per line: 'atom x y z tol' (# comments allowed). Uses --tether_k as the global force constant.")
			("tether_reference", value<std::string>(&tether_reference), "scaffold reference by COORDINATE (no indices): a plain 'x y z [tol]' list or a .pdb/.pdbqt (ATOM/HETATM coords). Each atom is resolved to the nearest input ligand atom internally. Uses --tether_k and --tether_tol as defaults. Mutually exclusive with --tether_file.")
			("dihedral_tether_file", value<std::string>(&dihedral_tether_file), "file with dihedral (torsion-angle) tethers, one per line: 'torsion_index ref [tol]' with angles in DEGREES (# comments allowed). ref=0 holds a torsion at the input-pose conformation. Uses --dihedral_tether_k as the global force constant and --dihedral_tether_tol when a line omits tol.")
			("dihedral_tether_k", value<double>(&dihedral_tether_k)->default_value(5.0), "dihedral tether force constant (kcal/mol/rad^2)")
			("dihedral_tether_tol", value<double>(&dihedral_tether_tol)->default_value(10.0), "dihedral tether tolerance (degrees); no penalty within this angular deviation")
			("tether_resolve_tol", value<double>(&tether_resolve_tol)->default_value(0.3), "[--tether_reference] coordinate-resolution radius (Angstrom): a reference atom must have an input-ligand atom within this distance to resolve. Default 0.3 (unchanged). Raise it if the input pose is slightly perturbed relative to the reference (e.g. re-perceived geometry).")
			("tether_ambiguity_tol", value<double>(&tether_ambiguity_tol)->default_value(0.5), "[--tether_reference] minimum gap (Angstrom) between the nearest and second-nearest movable ligand atoms for an unambiguous coordinate resolution. Default 0.5.")
			("tether_rank", value<std::string>(&tether_rank)->default_value("clean"), "Rank tethered poses by clean affinity, penalized affinity, filtered satisfaction, or deviation. Reported affinities stay penalty-free.")
		;
		options_description prepare("Scaffold tether preparation (non-docking)");
		prepare.add_options()
			("prepare_tether", bool_switch(&prepare_tether), "run the non-docking prep: match a scaffold in a reference and an analog (mol2), rigidly align the analog onto the reference over the scaffold, and write an aligned analog plus a reference-coordinate file for --tether_reference. No receptor/box needed.")
			("ref", value<std::string>(&pt_ref), "[--prepare_tether] reference ligand in its docked 3D pose (mol2)")
			("analog", value<std::string>(&pt_analog), "[--prepare_tether] analog ligand to align, any 3D conformer (mol2)")
			("scaffold_mol2", value<std::string>(&pt_scaffold_mol2), "[--prepare_tether] scaffold fragment as a mol2 (the query). Mutually exclusive with --scaffold_smarts.")
			("scaffold_smarts", value<std::string>(&pt_scaffold_smarts), "[--prepare_tether] scaffold as a SMARTS string (Stage 2; not yet implemented)")
			("out_ligand", value<std::string>(&pt_out_ligand), "[--prepare_tether] output path for the aligned analog (mol2)")
			("out_ref", value<std::string>(&pt_out_ref), "[--prepare_tether] output path for the reference-coordinate file consumed by --tether_reference")
			("scaffold_strict", bool_switch(&pt_strict), "[--prepare_tether] also require bond order/aromatic flag to match (default: element + connectivity)")
			("scaffold_min_frac", value<double>(&scaffold_min_frac)->default_value(0.7), "[--prepare_tether] minimum connected scaffold-atom fraction for partial-core fallback when full match fails (default 0.7 in --prepare_batch to match --sim 0.7; 1.0 = exact match only)")
			("prepare_batch", bool_switch(&pt_batch), "[--prepare_tether] batch mode: align every molecule in --analogs onto the --ref scaffold, writing <id>.mol2 + <id>_ref.txt into --out_dir")
			("analogs", value<std::string>(&pt_analogs), "[--prepare_tether --batch] multi-molecule mol2 of cluster members to align")
			("out_dir", value<std::string>(&pt_out_dir), "[--prepare_tether --batch] output directory for aligned <id>.mol2 and <id>_ref.txt (created if absent)")
			("cluster_ligands", bool_switch(&cluster_ligands), "run the non-docking scaffold clusterer: group a multi-molecule mol2 database by shared Bemis-Murcko core (rings + linkers) and write clusters.txt. No receptor/box needed.")
			("database", value<std::string>(&cl_database), "[--cluster_ligands] input multi-molecule Tripos mol2 (3D, explicit bonds + aromaticity)")
			("out_clusters", value<std::string>(&cl_out_clusters), "[--cluster_ligands] output clusters file")
			("core_dir", value<std::string>(&cl_core_dir), "[--cluster_ligands] optional directory for per-cluster core mol2 files (feed to --prepare_tether --scaffold_mol2)")
			("min_core", value<int>(&cl_min_core)->default_value(3), "[--cluster_ligands] minimum core heavy-atom count for a ligand to be clusterable")
			("max_core", value<int>(&cl_max_core)->default_value(64), "[--cluster_ligands] maximum core heavy-atom count")
			("sim", value<double>(&cl_sim)->default_value(1.0), "[--cluster_ligands] minimum shared-core fraction to merge near-scaffolds; 1.0 = exact isomorphism only")
			("cluster_strict", bool_switch(&cl_strict), "[--cluster_ligands] also require bond order/aromatic in core matching")
			("rigid_core", bool_switch(&cl_rigid_core), "[--cluster_ligands] also derive+emit a RIGID sub-core per cluster (largest connected aromatic/sp2 component, dropping sp3 flexible linkers). With --core_dir writes cluster_<id>_rigidcore.mol2 and records rigidcore_atoms in clusters.txt. Use it as --prepare_batch --scaffold_mol2 so --tether_reference resolves on flexible-core series.")
			("screen", bool_switch(&screen), "engine-native screening: build the grid ONCE and dock every *.pdbqt in --ligand_dir, pairing each with an optional per-ligand tether. Writes <stem>_docked.pdbqt into --out_dir and a results table; resumable (skips ligands already docked).")
			("ligand_dir", value<std::string>(&scr_ligand_dir), "[--screen] directory of ligand *.pdbqt files to dock")
			("ref_dir", value<std::string>(&scr_ref_dir), "[--screen] directory of <stem>_ref.txt tether references (paired to ligands by filename stem; a ligand with no ref is blind-docked and flagged)")
			("dihedral_tether_dir", value<std::string>(&scr_dihedral_dir), "[--screen] directory of <stem>.txt dihedral-tether files (optional; paired by stem)")
			("out_table", value<std::string>(&scr_out_table), "[--screen] output results table (CSV): id, tethered, affinity, num_modes, status, seconds")
		;
		options_description config("Configuration file (optional)");
		config.add_options()
			("config", value<std::string>(&config_name), "the above options can be put here")
		;
		options_description info("Information (optional)");
		info.add_options()
			("help",          bool_switch(&help), "display usage summary")
			("help_advanced", bool_switch(&help_advanced), "display usage summary with advanced options")
			("version",       bool_switch(&version), "display program version")
		;
		options_description desc, desc_config, desc_simple;
		desc       .add(inputs).add(search_area).add(outputs).add(advanced).add(tethering).add(prepare).add(misc).add(config).add(info);
		desc_config.add(inputs).add(search_area).add(outputs).add(advanced).add(tethering).add(prepare).add(misc);
		desc_simple.add(inputs).add(search_area).add(outputs).add(misc).add(config).add(info);

		std::cout << version_string << '\n';
		try {
			//store(parse_command_line(argc, argv, desc, command_line_style::default_style ^ command_line_style::allow_guessing), vm);
			store(command_line_parser(argc, argv)
				.options(desc)
				.style(command_line_style::default_style ^ command_line_style::allow_guessing)
				.positional(positional)
				.run(),
				vm);
			notify(vm);
		} catch(boost::program_options::error& e) {
			std::cerr << "Command line parse error: " << e.what() << '\n' << "\nCorrect usage:\n" << desc_simple << '\n';
			return 1;
		}

		if (vm.count("config")) {
			try {
				path name = make_path(config_name);
				ifile config_stream(name);
				store(parse_config_file(config_stream, desc_config), vm);
				notify(vm);
			}
			catch(boost::program_options::error& e) {
				std::cerr << "Configuration file parse error: " << e.what() << '\n' << "\nCorrect usage:\n" << desc_simple << '\n';
				return 1;
			}
		}

		const auto tether_rank_mode = Vina::parse_tether_rank(tether_rank);

		if (help) {
			std::cout << desc_simple << '\n';
			return 0;
		}

		if (help_advanced) {
			std::cout << desc << '\n';
			return 0;
		}

		if (version) {
			return 0;
		}

		// Non-docking scaffold-prep mode. Dispatched here, before any receptor/maps/
		// scoring-function validation, because it needs none of those. It reads only
		// mol2 ligands + a scaffold and writes an aligned analog and a reference file.
		if (prepare_tether) {
			prepare_tether_options pt;
			pt.ref_file          = pt_ref;
			pt.analog_file       = pt_analog;
			pt.scaffold_mol2     = pt_scaffold_mol2;
			pt.scaffold_smarts   = pt_scaffold_smarts;
			pt.out_ligand        = pt_out_ligand;
			pt.out_ref           = pt_out_ref;
			pt.strict_bonds      = pt_strict;
			pt.batch             = pt_batch;
			pt.analogs_file      = pt_analogs;
			pt.out_dir           = pt_out_dir;
			pt.min_scaffold_frac = (pt_batch || !vm["scaffold_min_frac"].defaulted()) ? scaffold_min_frac : 1.0;
			// The diagnostic must use the thresholds the user will dock with.
			pt.resolve_tol       = tether_resolve_tol;
			pt.ambiguity_tol     = tether_ambiguity_tol;
			return pt_batch ? run_prepare_tether_batch(pt) : run_prepare_tether(pt);
		}

		// Non-docking scaffold clusterer (STEP 1 of the screening pipeline). Like
		// --prepare_tether it needs no receptor/box, so it is dispatched here.
		if (cluster_ligands) {
			cluster_options cl;
			cl.database     = cl_database;
			cl.out_clusters = cl_out_clusters;
			cl.core_dir     = cl_core_dir;
			cl.min_core     = cl_min_core;
			cl.max_core     = cl_max_core;
			cl.sim          = cl_sim;
			cl.strict_bonds = cl_strict;
			cl.rigid_core   = cl_rigid_core;
			return run_cluster_ligands(cl);
		}

		if (verbosity > 0) {
			std::cout << cite_message << '\n';
		}

		if (vm.count("receptor") && vm.count("maps")) {
			std::cerr << "ERROR: Cannot specify both receptor and affinity maps at the same time, --flex argument is allowed with receptor or maps.\n";
			exit(EXIT_FAILURE);
		}

		if (sf_name.compare("vina") == 0 || sf_name.compare("vinardo") == 0) {
			if (!vm.count("receptor") && !vm.count("maps")) {
				std::cerr << desc_simple << "ERROR: The receptor or affinity maps must be specified.\n";
				exit(EXIT_FAILURE);
			}
		} else if (sf_name.compare("ad4") == 0) {
			if (vm.count("receptor")) {
				std::cerr << "ERROR: No receptor allowed, only --flex argument with the AD4 scoring function.\n";
				exit(EXIT_FAILURE);
			}
			if (!vm.count("maps")) {
				std::cerr << desc_simple << "\n\nERROR: Affinity maps are missing.\n";
				exit(EXIT_FAILURE);
			}
		} else {
			std::cerr << desc_simple << "Scoring function " << sf_name << " unknown.\n";
			exit(EXIT_FAILURE);
		}

		if (!vm.count("ligand") && !vm.count("batch") && !screen) {
			std::cerr << desc_simple << "\n\nERROR: Missing ligand(s).\n";
			exit(EXIT_FAILURE);
		} else if (vm.count("ligand") && vm.count("batch")) {
			std::cerr << desc_simple << "\n\nERROR: Can't use both --ligand and --batch arguments simultaneously.\n";
			exit(EXIT_FAILURE);
		} else if (vm.count("batch") && !vm.count("dir")) {
			std::cerr << desc_simple << "\n\nERROR: Need to specify an output directory for batch mode.\n";
			exit(EXIT_FAILURE);
		} else if (vm.count("dir")) {
			if (!is_directory(out_dir)) {
				std::cerr << "ERROR: Directory " << out_dir << " does not exist.\n";
				exit(EXIT_FAILURE);
			}
		} else if (vm.count("ligand") && vm.count("dir")) {
			std::cerr << "WARNING: In ligand mode, --dir argument is ignored.\n";
		}

		if (!score_only) {
			if (!vm.count("out") && ligand_names.size() == 1) {
				out_name = default_output(ligand_names[0]);
				std::cout << "Output will be " << out_name << '\n';
			} else if (!vm.count("out") && ligand_names.size() >= 1) {
				std::cerr << desc_simple << "\n\nERROR: Output name must be defined when docking simultaneously multiple ligands.\n";
				exit(EXIT_FAILURE);
			}
		}

		if (verbosity > 0) {
			std::cout << "Scoring function : " << sf_name << "\n";
			if (vm.count("receptor"))
				std::cout << "Rigid receptor: " << rigid_name << "\n";
			if (vm.count("flex"))
				std::cout << "Flex receptor: " << flex_name << "\n";
			if (ligand_names.size() == 1) {
				std::cout << "Ligand: " << ligand_names[0] << "\n";
			} else if (ligand_names.size() > 1) {
				std::cout << "Ligands:\n";
				VINA_RANGE(i, 0, ligand_names.size()) {
					std::cout << "  - " << ligand_names[i] << "\n";
				}
			} else if (batch_ligand_names.size() > 1) {
				std::cout << "Ligands (batch mode): " << batch_ligand_names.size() << " molecules\n";
			}
			if (!vm.count("maps") && !autobox) {
				std::cout << "Grid center: X " << center_x << " Y " << center_y << " Z " << center_z << "\n";
				std::cout << "Grid size  : X " << size_x << " Y " << size_y << " Z " << size_z << "\n";
				std::cout << "Grid space : " << grid_spacing << "\n";
			} else if (autobox) {
				std::cout << "Grid center: ligand center (autobox)\n";
				std::cout << "Grid size  : ligand size + " << buffer_size << " A in each dimension (autobox)\n";
				std::cout << "Grid space : " << grid_spacing << "\n";
			}
			std::cout << "Exhaustiveness: " << exhaustiveness << "\n";
			std::cout << "CPU: " << cpu << "\n";
			if (!vm.count("seed"))
				std::cout << "Seed: " << seed << "\n";
			std::cout << "Verbosity: " << verbosity << "\n";
			std::cout << "\n";
		}

		Vina v(sf_name, cpu, seed, verbosity, no_refine);
		v.set_tether_rank(tether_rank_mode);

		// rigid_name variable can be ignored for AD4
		if (vm.count("receptor") || vm.count("flex"))
			v.set_receptor(rigid_name, flex_name);

		// Technically we don't have to initialize weights,
		// because they are initialized during the Vina object creation with the default weights
		// but we still do it in case the user decided to change them
		if (sf_name.compare("vina") == 0) {
			v.set_vina_weights(weight_gauss1, weight_gauss2, weight_repulsion,
							   weight_hydrophobic, weight_hydrogen, weight_glue, weight_rot);
		} else if (sf_name.compare("vinardo") == 0) {
			v.set_vinardo_weights(weight_vinardo_gauss1, weight_vinardo_repulsion,
								  weight_vinardo_hydrophobic, weight_vinardo_hydrogen, weight_glue, weight_rot);
		} else {
			v.set_ad4_weights(weight_ad4_vdw, weight_ad4_hb, weight_ad4_elec,
							  weight_ad4_dsolv, weight_glue, weight_ad4_rot);
			v.load_maps(maps);

			// It works, but why would you do this?!
			if (vm.count("write_maps"))
				v.write_maps(out_maps);
		}

		if (vm.count("ligand")) {
			v.set_ligand_from_file(ligand_names);

			if (sf_name.compare("vina") == 0 || sf_name.compare("vinardo") == 0) {
				if (vm.count("maps")) {
					v.load_maps(maps);
				} else {
					// Will compute maps only for Vina atom types in the ligand(s)
					// In the case users ask for score and local only with the autobox arg, we compute the optimal box size for it/them.
					if ((score_only || local_only) && autobox) {
						std::vector<double> dim = v.grid_dimensions_from_ligand(buffer_size);
						v.compute_vina_maps(dim[0], dim[1], dim[2], dim[3], dim[4], dim[5], grid_spacing, force_even_voxels);
					} else {
						v.compute_vina_maps(center_x, center_y, center_z, size_x, size_y, size_z, grid_spacing, force_even_voxels);
					}

					if (vm.count("write_maps"))
						v.write_maps(out_maps);
				}
			}

			// Add tethers if the user specified any (ligand is initialized and maps are computed here)
			// Coordinate-based scaffold tethering resolves indices internally; it
			// cannot be combined with the hand-indexed --tether_file.
			bool has_tether_reference = vm.count("tether_reference") && !tether_reference.empty();
			bool has_tether_file      = vm.count("tether_file") && !tether_file.empty();
			if (has_tether_reference && has_tether_file) {
				std::cerr << "ERROR: --tether_reference and --tether_file are mutually exclusive.\n";
				exit(EXIT_FAILURE);
			}

			// Coordinate reference: resolve each scaffold atom to an internal
			// movable-atom index and attach a position tether (indices, provenance
			// lines, and struct build all handled inside Vina).
			if (has_tether_reference) {
				std::vector<tether_reference_atom> refs = read_tether_reference_file(tether_reference);
				v.add_tethers_from_reference(refs, tether_k, tether_tol, tether_resolve_tol, tether_ambiguity_tol);
			}

			// Multi-atom tether file (rDock-style scaffold tethering)
			if (has_tether_file) {
				std::vector<tether_restraint> file_tethers = read_tether_file(tether_file, tether_k);
				sz far_anchors = 0;
				double worst_anchor = 0.0;
				VINA_FOR_IN(i, file_tethers) {
					const tether_restraint& t = file_tethers[i];
					// v.add_tether does the movable-atom bounds check and prints the confirmation line per atom
					const double d = v.add_tether((int)t.atom, t.ref[0], t.ref[1], t.ref[2], t.k, t.tol);
					if (d > TETHER_ANCHOR_WARN_A) ++far_anchors;
					if (d > worst_anchor) worst_anchor = d;
				}
				// One summary line, not one per atom: a probe run that lists every index with a
				// dummy reference would otherwise print a warning for every atom in the ligand.
				if (far_anchors > 0) {
					std::cerr << std::fixed << std::setprecision(1)
					          << "WARNING: " << far_anchors << " of " << file_tethers.size()
					          << " --tether_file anchors are more than " << TETHER_ANCHOR_WARN_A
					          << " A from the atom they name (worst " << std::setprecision(2)
					          << worst_anchor << " A).\n"
					          << "         --tether_file takes the engine's movable-atom indices, which are a\n"
					          << "         permutation of PDBQT line order, not the line numbers themselves.\n"
					          << "         Generate the file with benchmark/make_tether_file.py, or use\n"
					          << "         --tether_reference, which resolves anchors by proximity.\n"
					          << std::resetiosflags(std::ios::fixed);
				}
			}

			// Single-atom tether (existing, keep working)
			if (vm.count("tether_atom") && tether_atom >= 0) {
				if (!vm.count("tether_x") || !vm.count("tether_y") || !vm.count("tether_z")) {
					std::cerr << "ERROR: --tether_atom requires --tether_x, --tether_y, and --tether_z.\n";
					exit(EXIT_FAILURE);
				}
				v.add_tether(tether_atom, tether_x, tether_y, tether_z, tether_k, tether_tol);
			}

			// Dihedral (torsion-angle) tether file
			if (vm.count("dihedral_tether_file") && !dihedral_tether_file.empty()) {
				std::vector<dihedral_restraint> file_dtethers =
					read_dihedral_tether_file(dihedral_tether_file, dihedral_tether_k, dihedral_tether_tol);
				VINA_FOR_IN(i, file_dtethers) {
					const dihedral_restraint& t = file_dtethers[i];
					// v.add_dihedral_tether does the torsion-index bounds check and prints
					// the confirmation line. API takes radians (as parsed from the file).
					v.add_dihedral_tether((int)t.torsion_index, t.ref, t.k, t.tol);
				}
			}

			if (randomize_only) {
				v.randomize();
				v.write_pose(out_name);
			} else if (score_only) {
				std::vector<double> energies;
				if (std::isnan(unbound_energy)) {
					energies = v.score();
				} else {
					energies = v.score(unbound_energy);
				}
				v.show_score(energies);
			} else if (local_only) {
				std::vector<double> energies;
				energies = v.optimize();
				v.write_pose(out_name);
				v.show_score(energies);
			} else {
				v.global_search(exhaustiveness, num_modes, min_rmsd, max_evals);
				v.write_poses(out_name, num_modes, energy_range);
			}
		} else if (vm.count("batch")) {
			if (sf_name.compare("vina") == 0 || sf_name.compare("vinardo") == 0) {
				if (vm.count("maps")) {
					v.load_maps(maps);
				} else {
					// Will compute maps for all Vina atom types
					v.compute_vina_maps(center_x, center_y, center_z, size_x, size_y, size_z, grid_spacing);

					if (vm.count("write_maps"))
						v.write_maps(out_maps);
				}
			}

			// Iter all .pdbqt files in the batch input directory
			if (batch_ligand_names.size() == 1 && is_directory(batch_ligand_names[0])) {
				std::string in_dir = batch_ligand_names[0];
				batch_ligand_names.clear();
				for (const auto& entry : boost::filesystem::directory_iterator(in_dir)) {
					if (entry.path().extension() == ".pdbqt") {
						batch_ligand_names.push_back(entry.path().string());
					}
				}
			}

			std::set<std::string> repeated_names;
			std::set<std::string> raw_names;
			std::string name;
			VINA_RANGE(i, 0, batch_ligand_names.size()) {
				name = get_filename(batch_ligand_names[i]);
				if (raw_names.count(name)) {
					repeated_names.insert(name);
				}
				raw_names.insert(name);
			}
			std::unordered_map<std::string, int> instance_counter;

			std::size_t failed_ligand_parsing = 0;
			VINA_RANGE(i, 0, batch_ligand_names.size()) {
				name = get_filename(batch_ligand_names[i]);
				if (repeated_names.count(name)) {
					if (instance_counter.count(name)) {
						instance_counter[name] += 1;
					} else {
						instance_counter[name] = 1;
					}
					out_name = default_output(name, out_dir, instance_counter[name]);
				} else {
					out_name = default_output(name, out_dir);
				}

				try {
					v.set_ligand_from_file(batch_ligand_names[i]);
				}
				catch(pdbqt_parse_error& e) {
					std::cerr << e.what();
					std::cout << "Failed parsing " << batch_ligand_names[i] << ". Skipping it.\n";
					failed_ligand_parsing++;
					continue;
				}

				if (randomize_only) {
					v.randomize();
					v.write_pose(out_name);
				} else if (score_only) {
					if (std::isnan(unbound_energy)) {
						v.score();
					} else {
						v.score(unbound_energy);
					}
				} else if (local_only) {
					v.optimize();
					v.write_pose(out_name);
				} else {
					v.global_search(exhaustiveness, num_modes, min_rmsd, max_evals);
					v.write_poses(out_name, num_modes, energy_range);
				}
			}
			if (repeated_names.size()) {
				std::cout << "Found " << repeated_names.size() << " repeated filenames in the input batch.\n";
				std::cout << "The corresponding output filenames are suffixed with _instance<n>_out.pdbqt\n";
			}
			if (failed_ligand_parsing) {
				std::cout << "Failed to parse " << failed_ligand_parsing << " ligands.\n";
			}
		} else if (screen) {
			// ---- Engine-native screening: grid built ONCE, dock a directory of ligands ----
			// Each ligand is paired by filename stem with an optional --ref_dir/<stem>_ref.txt
			// tether (missing -> blind, flagged) and an optional --dihedral_tether_dir/<stem>.txt.
			// Per-ligand failures are recorded and skipped; already-docked ligands are skipped
			// (resumable). The receptor is read once and the grid maps are computed once.
			if (scr_ligand_dir.empty() || pt_out_dir.empty()) {
				std::cerr << "ERROR: --screen requires --ligand_dir and --out_dir.\n";
				exit(EXIT_FAILURE);
			}
			if (!boost::filesystem::is_directory(scr_ligand_dir)) {
				std::cerr << "ERROR: --ligand_dir is not a directory: " << scr_ligand_dir << "\n";
				exit(EXIT_FAILURE);
			}
			// Grid once (all Vina atom types), exactly like --batch.
			if (sf_name.compare("vina") == 0 || sf_name.compare("vinardo") == 0) {
				if (vm.count("maps")) v.load_maps(maps);
				else                  v.compute_vina_maps(center_x, center_y, center_z, size_x, size_y, size_z, grid_spacing);
			}
			boost::filesystem::create_directories(pt_out_dir);

			std::vector<std::string> ligs;
			for (boost::filesystem::directory_iterator it(scr_ligand_dir), end; it != end; ++it)
				if (it->path().extension() == ".pdbqt")
					ligs.push_back(it->path().string());
			std::sort(ligs.begin(), ligs.end());   // deterministic order

			std::ofstream table;
			bool have_table = !scr_out_table.empty();
			if (have_table) {
				table.open(scr_out_table.c_str());
				table << "id,tethered,affinity,num_modes,status,seconds\n";
			}

			std::cout << "screen: " << ligs.size() << " ligands; grid built once; out_dir " << pt_out_dir << "\n";
			int n_ok = 0, n_teth = 0, n_blind = 0, n_skip = 0, n_cached = 0;
			for (sz i = 0; i < ligs.size(); ++i) {
				std::string stem = boost::filesystem::path(ligs[i]).stem().string();
				std::string out = pt_out_dir + "/" + stem + "_docked.pdbqt";
				if (boost::filesystem::exists(out)) {          // resumable
					++n_cached;
					if (have_table) table << stem << ",-,-,-,cached,0\n";
					continue;
				}
				std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
				try {
					v.set_ligand_from_file(ligs[i]);
				} catch (const std::exception& e) {
					std::cerr << "  [skip] " << stem << " parse error: " << e.what() << "\n";
					if (have_table) table << stem << ",-,-,-,parse_error,0\n";
					++n_skip; continue;
				}
				bool teth = false;
				if (!scr_ref_dir.empty()) {
					std::string ref = scr_ref_dir + "/" + stem + "_ref.txt";
					if (boost::filesystem::exists(ref)) {
						try {
							std::vector<tether_reference_atom> refs = read_tether_reference_file(ref);
							v.add_tethers_from_reference(refs, tether_k, tether_tol, tether_resolve_tol, tether_ambiguity_tol);
							teth = true;
						} catch (const std::exception& e) {
							std::cerr << "  [skip] " << stem << " tether resolve failed: " << e.what() << "\n";
							v.clear_tethers();
							if (have_table) table << stem << ",-,-,-,tether_error,0\n";
							++n_skip; continue;
						}
					}
				}
				if (!scr_dihedral_dir.empty()) {
					std::string dref = scr_dihedral_dir + "/" + stem + ".txt";
					if (boost::filesystem::exists(dref)) {
						try {
							std::vector<dihedral_restraint> dts =
								read_dihedral_tether_file(dref, dihedral_tether_k, dihedral_tether_tol);
							VINA_FOR_IN(j, dts)
								v.add_dihedral_tether((int)dts[j].torsion_index, dts[j].ref, dts[j].k, dts[j].tol);
							// A ligand restrained ONLY by a dihedral file is still a restrained
							// run; without this it was written to the table as tethered=0, which
							// silently mislabels every dihedral-only row. (codex finding.)
							teth = teth || !dts.empty();
						} catch (const std::exception& e) {
							std::cerr << "  [skip] " << stem << " dihedral tether failed: " << e.what() << "\n";
							v.clear_tethers();
							v.clear_dihedral_tethers();
							if (have_table) table << stem << ",-,-,-,dihedral_error,0\n";
							++n_skip; continue;
						}
					}
				}
				try {
					v.global_search(exhaustiveness, num_modes, min_rmsd, max_evals);
				} catch (const std::exception& e) {
					std::cerr << "  [skip] " << stem << " dock failed: " << e.what() << "\n";
					v.clear_tethers(); v.clear_dihedral_tethers();
					if (have_table) table << stem << ",-,-,-,dock_error,0\n";
					++n_skip; continue;
				}
				v.write_poses(out, num_modes, energy_range);
				std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
				double secs = std::chrono::duration_cast<std::chrono::duration<double> >(t1 - t0).count();

				double best = 0; int nmodes = 0; bool got = false;   // parse best affinity from the written pose
				{
					std::ifstream pf(out.c_str());
					std::string ln;
					while (std::getline(pf, ln))
						if (ln.compare(0, 19, "REMARK VINA RESULT:") == 0) {
							++nmodes;
							if (!got) { std::istringstream ss(ln.substr(19)); ss >> best; got = true; }
						}
				}
				if (have_table)
					table << stem << ',' << (teth ? 1 : 0) << ','
					      << std::fixed << std::setprecision(3) << best << ',' << nmodes << ",ok,"
					      << std::setprecision(2) << secs << "\n";
				std::cout << "  [ok] " << stem << (teth ? " (tethered)" : " (blind)")
				          << "  aff " << best << "  " << secs << " s\n";
				v.clear_tethers(); v.clear_dihedral_tethers();
				++n_ok; if (teth) ++n_teth; else ++n_blind;
			}
			if (have_table) table.close();
			std::cout << "screen done: " << n_ok << " docked (" << n_teth << " tethered, "
			          << n_blind << " blind), " << n_skip << " skipped, " << n_cached << " cached; table "
			          << (have_table ? scr_out_table : std::string("(none)")) << "\n";
		}
	}

	catch(pdbqt_parse_error& e) {
		std::cerr << e.what();
		return 1;
	}
	catch(file_error& e) {
		std::cerr << "\n\nError: could not open \"" << e.name.string() << "\" for " << (e.in ? "reading" : "writing") << ".\n";
		return 1;
	}
	catch(boost::filesystem::filesystem_error& e) {
		std::cerr << "\n\nFile system error: " << e.what() << '\n';
		return 1;
	}
	catch(usage_error& e) {
		std::cerr << "\n\nUsage error: " << e.what() << ".\n";
		return 1;
	}
	catch(std::bad_alloc&) {
		std::cerr << "\n\nError: insufficient memory!\n";
		return 1;
	}

	// Errors that shouldn't happen:
	catch(std::exception& e) {
		std::cerr << "\n\nAn error occurred: " << e.what() << ". " << error_message;
		return 1;
	}
	catch(internal_error& e) {
		std::cerr << "\n\nAn internal error occurred in " << e.file << "(" << e.line << "). " << error_message;
		return 1;
	}
	catch(...) {
		std::cerr << "\n\nAn unknown error occurred. " << error_message;
		return 1;
	}
}
