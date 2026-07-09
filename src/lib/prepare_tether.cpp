#include "prepare_tether.h"

#include "mol2.h"
#include "subgraph_match.h"
#include "smarts.h"
#include "kabsch.h"

#include <iostream>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <stdexcept>

// Collects the scaffold atom coordinates of `mol` in query-atom order, given a match.
static std::vector<vec> scaffold_coords(const mol2_molecule& mol, const std::vector<int>& match) {
	std::vector<vec> out;
	out.reserve(match.size());
	for (sz i = 0; i < match.size(); ++i)
		out.push_back(mol.atoms[match[i]].coord);
	return out;
}

int run_prepare_tether(const prepare_tether_options& opt) {
	try {
		// --- Validate options ---
		if (opt.ref_file.empty() || opt.analog_file.empty()) {
			std::cerr << "ERROR: --prepare_tether requires --ref and --analog.\n";
			return 1;
		}
		if (opt.out_ligand.empty() || opt.out_ref.empty()) {
			std::cerr << "ERROR: --prepare_tether requires --out_ligand and --out_ref.\n";
			return 1;
		}
		bool have_mol2   = !opt.scaffold_mol2.empty();
		bool have_smarts = !opt.scaffold_smarts.empty();
		if (have_mol2 == have_smarts) {
			std::cerr << "ERROR: specify exactly one of --scaffold_mol2 or --scaffold_smarts.\n";
			return 1;
		}

		// --- Read molecules ---
		mol2_molecule ref      = read_mol2(opt.ref_file);
		mol2_molecule analog   = read_mol2(opt.analog_file);

		// --- Build the scaffold query, either from a mol2 fragment or a SMARTS ---
		query_graph query;
		std::string scaffold_desc;
		match_mode  mode;
		if (have_smarts) {
			// A SMARTS carries its own per-atom/bond predicates; the mol2 mode flags
			// (element-connectivity vs strict) do not apply, so match in default mode.
			query = parse_smarts(opt.scaffold_smarts);
			scaffold_desc = "SMARTS \"" + opt.scaffold_smarts + "\"";
			mode = MATCH_ELEMENT_CONNECTIVITY;
		} else {
			mol2_molecule scaffold = read_mol2(opt.scaffold_mol2);
			query = query_graph_from_mol2(scaffold);
			std::ostringstream sd;
			sd << opt.scaffold_mol2 << " (" << scaffold.atoms.size() << " atoms)";
			scaffold_desc = sd.str();
			mode = opt.strict_bonds ? MATCH_STRICT_BONDS : MATCH_ELEMENT_CONNECTIVITY;
		}

		std::cout << "prepare_tether:\n";
		std::cout << "  reference : " << opt.ref_file << " (" << ref.atoms.size() << " atoms)\n";
		std::cout << "  analog    : " << opt.analog_file << " (" << analog.atoms.size() << " atoms)\n";
		std::cout << "  scaffold  : " << scaffold_desc << " (" << query.atoms.size() << " query atoms)\n";
		std::cout << "  matching  : " << (have_smarts ? "SMARTS predicates (element/aromatic/ring/charge + bond)"
		                                 : opt.strict_bonds ? "element + strict bond order/aromatic"
		                                                    : "element + connectivity (default)") << "\n";

		// --- Match scaffold in the reference (A) ---
		std::vector<std::vector<int> > matchesA = find_subgraph_matches(query, ref, mode);
		if (matchesA.empty()) {
			std::cerr << "ERROR: scaffold not found in reference ligand (" << opt.ref_file << ").\n";
			return 1;
		}
		if (matchesA.size() > 1)
			std::cerr << "WARNING: scaffold matched the reference " << matchesA.size()
			          << " times (symmetric); using the first match.\n";
		const std::vector<int>& mA = matchesA[0];
		std::vector<vec> ref_scaffold = scaffold_coords(ref, mA);

		// --- Match scaffold in the analog (B); pick the lowest-RMSD superposition ---
		std::vector<std::vector<int> > matchesB = find_subgraph_matches(query, analog, mode);
		if (matchesB.empty()) {
			std::cerr << "ERROR: scaffold not found in analog ligand (" << opt.analog_file << ").\n";
			return 1;
		}

		fl best_rmsd = max_fl;
		rigid_transform best_tf;
		sz best_idx = 0;
		for (sz m = 0; m < matchesB.size(); ++m) {
			std::vector<vec> b_scaffold = scaffold_coords(analog, matchesB[m]);
			// Superpose B's scaffold onto A's scaffold (query-index correspondence).
			rigid_transform tf = kabsch_superpose(b_scaffold, ref_scaffold);
			std::vector<vec> moved;
			moved.reserve(b_scaffold.size());
			for (sz i = 0; i < b_scaffold.size(); ++i)
				moved.push_back(tf.apply(b_scaffold[i]));
			fl rmsd = point_set_rmsd(moved, ref_scaffold);
			if (rmsd < best_rmsd) {
				best_rmsd = rmsd;
				best_tf = tf;
				best_idx = m;
			}
		}
		std::cout << "  reference matches: " << matchesA.size() << " (using first)\n";
		std::cout << "  analog matches   : " << matchesB.size()
		          << " (using match #" << (best_idx + 1) << ", lowest RMSD)\n";
		std::cout << std::fixed << std::setprecision(4)
		          << "  scaffold RMSD after alignment: " << best_rmsd << " A\n";

		// --- Apply the chosen rigid transform to ALL analog atoms ---
		for (sz i = 0; i < analog.atoms.size(); ++i)
			analog.atoms[i].coord = best_tf.apply(analog.atoms[i].coord);

		// --- Write outputs ---
		write_mol2(analog, opt.out_ligand);

		std::ofstream refout(opt.out_ref.c_str());
		if (!refout) {
			std::cerr << "ERROR: cannot open --out_ref for writing: " << opt.out_ref << "\n";
			return 1;
		}
		refout << "# reference scaffold coordinates for --tether_reference\n";
		refout << "# generated by 'vina --prepare_tether'\n";
		refout << std::fixed << std::setprecision(3);
		for (sz i = 0; i < ref_scaffold.size(); ++i)
			refout << ref_scaffold[i][0] << " " << ref_scaffold[i][1] << " " << ref_scaffold[i][2] << "\n";

		std::cout << "  wrote aligned analog   -> " << opt.out_ligand << "\n";
		std::cout << "  wrote reference coords -> " << opt.out_ref
		          << " (" << ref_scaffold.size() << " atoms)\n";
		std::cout << "Next: prepare " << opt.out_ligand << " with Meeko, then dock with"
		             " --tether_reference " << opt.out_ref << ".\n";
		return 0;
	} catch (const std::exception& e) {
		std::cerr << "ERROR (prepare_tether): " << e.what() << "\n";
		return 1;
	}
}
