// Standalone unit test for subgraph_match.cpp. Build:
//   g++ -std=c++11 -I src/lib src/lib/subgraph_match_test.cpp \
//       src/lib/subgraph_match.cpp src/lib/mol2.cpp src/lib/kabsch.cpp -o subgraph_match_test
#include <iostream>
#include <algorithm>
#include <string>
#include <vector>
#include <cmath>
#include "subgraph_match.h"
#include "kabsch.h" // Test 5 exercises the lowest-RMSD selection over symmetric matches

static int failures = 0;
static void check(bool ok, const std::string& msg) {
	std::cout << (ok ? "  PASS " : "  FAIL ") << msg << "\n";
	if (!ok) ++failures;
}

// Builds a mol2_molecule from element symbols and bonds (a, b, type-token).
static mol2_molecule make_mol(const std::vector<std::string>& elements,
                              const std::vector<std::pair<std::pair<int,int>, std::string> >& bonds) {
	mol2_molecule m;
	for (sz i = 0; i < elements.size(); ++i) {
		mol2_atom a;
		a.id = (int)i + 1;
		a.name = elements[i];
		a.coord = vec(0, 0, 0);
		a.sybyl = elements[i];
		a.element = elements[i];
		a.raw_line = 0;
		m.atoms.push_back(a);
	}
	for (sz i = 0; i < bonds.size(); ++i) {
		mol2_bond b;
		b.a = bonds[i].first.first;
		b.b = bonds[i].first.second;
		b.type = bonds[i].second;
		b.aromatic = (b.type == "ar");
		b.order = (b.type == "1") ? 1 : (b.type == "2") ? 2 : (b.type == "3") ? 3 : (b.type == "am") ? 1 : 0;
		m.bonds.push_back(b);
	}
	m.build_adjacency();
	return m;
}

// Like make_mol but also sets 3D coordinates (for the RMSD-selection test).
static mol2_molecule make_mol_xyz(const std::vector<std::string>& elements,
                                  const std::vector<vec>& coords,
                                  const std::vector<std::pair<std::pair<int,int>, std::string> >& bonds) {
	mol2_molecule m = make_mol(elements, bonds);
	for (sz i = 0; i < m.atoms.size(); ++i)
		m.atoms[i].coord = coords[i];
	return m;
}

// A fixed rigid transform (rotation about all axes + translation), independent of
// Kabsch's internals, used to place the analog in a different pose.
static vec rigid_move(const vec& v) {
	fl a = 0.6, b = -0.9, c = 1.7;
	vec r1(v[0], std::cos(c)*v[1] - std::sin(c)*v[2], std::sin(c)*v[1] + std::cos(c)*v[2]);
	vec r2(std::cos(b)*r1[0] + std::sin(b)*r1[2], r1[1], -std::sin(b)*r1[0] + std::cos(b)*r1[2]);
	vec r3(std::cos(a)*r2[0] - std::sin(a)*r2[1], std::sin(a)*r2[0] + std::cos(a)*r2[1], r2[2]);
	return r3 + vec(7.0, -3.0, 5.0);
}

// Kabsch RMSD of a match's target atoms (in query order) superimposed onto refCoords.
static fl match_rmsd(const mol2_molecule& target, const std::vector<int>& match,
                     const std::vector<vec>& refCoords) {
	std::vector<vec> src;
	for (sz i = 0; i < match.size(); ++i)
		src.push_back(target.atoms[match[i]].coord);
	rigid_transform tf = kabsch_superpose(src, refCoords);
	std::vector<vec> moved;
	for (sz i = 0; i < src.size(); ++i)
		moved.push_back(tf.apply(src[i]));
	return point_set_rmsd(moved, refCoords);
}

// A 6-membered ring with the given element list and bond type on every ring bond.
static mol2_molecule make_ring(const std::vector<std::string>& elements, const std::string& bondtype) {
	std::vector<std::pair<std::pair<int,int>, std::string> > bonds;
	int n = (int)elements.size();
	for (int i = 0; i < n; ++i)
		bonds.push_back(std::make_pair(std::make_pair(i, (i + 1) % n), bondtype));
	return make_mol(elements, bonds);
}

// A benzene ring with alternating Kekule single/double bonds.
static mol2_molecule make_kekule_benzene() {
	std::vector<std::string> el(6, "C");
	std::vector<std::pair<std::pair<int,int>, std::string> > bonds;
	for (int i = 0; i < 6; ++i)
		bonds.push_back(std::make_pair(std::make_pair(i, (i + 1) % 6), (i % 2 == 0) ? "2" : "1"));
	return make_mol(el, bonds);
}

int main(int argc, char** argv) {
	std::vector<std::string> six_c(6, "C");

	// --- Test 1: benzene into benzene -> 12 automorphisms (6 rotations x 2 flips) ---
	{
		mol2_molecule benz = make_ring(six_c, "ar");
		query_graph q = query_graph_from_mol2(benz);
		std::vector<std::vector<int> > matches = find_subgraph_matches(q, benz, MATCH_ELEMENT_CONNECTIVITY);
		std::cout << "    benzene->benzene matches = " << matches.size() << "\n";
		check(matches.size() == 12, "symmetry: aromatic C6 ring has 12 automorphisms");
	}

	// --- Test 2: element discrimination -- pyridine query does NOT match benzene ---
	{
		std::vector<std::string> pyr; pyr.push_back("N");
		for (int i = 0; i < 5; ++i) pyr.push_back("C");
		mol2_molecule pyridine = make_ring(pyr, "ar");
		mol2_molecule benzene  = make_ring(six_c, "ar");
		query_graph qpyr = query_graph_from_mol2(pyridine);

		std::vector<std::vector<int> > none = find_subgraph_matches(qpyr, benzene, MATCH_ELEMENT_CONNECTIVITY);
		check(none.empty(), "element: pyridine query finds no match in benzene");

		// pyridine into pyridine -> 2 matches (identity + mirror through N and para-C)
		std::vector<std::vector<int> > self = find_subgraph_matches(qpyr, pyridine, MATCH_ELEMENT_CONNECTIVITY);
		std::cout << "    pyridine->pyridine matches = " << self.size() << "\n";
		check(self.size() == 2, "symmetry: pyridine ring has exactly 2 automorphisms");
	}

	// --- Test 3: strict vs default on a Kekule/aromatic mismatch ---
	{
		mol2_molecule aromatic_query_mol = make_ring(six_c, "ar"); // query drawn as aromatic
		query_graph q = query_graph_from_mol2(aromatic_query_mol);
		mol2_molecule kekule = make_kekule_benzene();               // target drawn as Kekule

		std::vector<std::vector<int> > def = find_subgraph_matches(q, kekule, MATCH_ELEMENT_CONNECTIVITY);
		std::cout << "    aromatic-query vs Kekule-target (default) matches = " << def.size() << "\n";
		check(def.size() == 12, "default rule: connectivity match ignores Kekule vs aromatic");

		std::vector<std::vector<int> > strict = find_subgraph_matches(q, kekule, MATCH_STRICT_BONDS);
		std::cout << "    aromatic-query vs Kekule-target (strict) matches = " << strict.size() << "\n";
		check(strict.empty(), "strict rule: aromatic query rejects a Kekule target");
	}

	// --- Test 4: a proper sub-fragment (fused bicyclic core embedded in a larger target) ---
	{
		// Query: naphthalene-like fused bicyclic, 10 aromatic carbons, shared edge (0-1).
		std::vector<std::string> ten_c(10, "C");
		std::vector<std::pair<std::pair<int,int>, std::string> > bonds;
		int ringA[6] = {0, 1, 2, 3, 4, 5};   // ring A: 0-1-2-3-4-5-0
		int ringB[6] = {0, 1, 6, 7, 8, 9};   // ring B shares edge 0-1: 1-6-7-8-9-0
		for (int i = 0; i < 6; ++i) bonds.push_back(std::make_pair(std::make_pair(ringA[i], ringA[(i+1)%6]), std::string("ar")));
		// ring B edges excluding the shared 0-1 (already added)
		bonds.push_back(std::make_pair(std::make_pair(1, 6), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(6, 7), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(7, 8), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(8, 9), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(9, 0), std::string("ar")));
		mol2_molecule naph = make_mol(ten_c, bonds);
		query_graph q = query_graph_from_mol2(naph);

		// Target = same core plus an extra substituent carbon hanging off atom 3.
		std::vector<std::string> tgt_el(ten_c); tgt_el.push_back("C");
		std::vector<std::pair<std::pair<int,int>, std::string> > tgt_bonds(bonds);
		tgt_bonds.push_back(std::make_pair(std::make_pair(3, 10), std::string("1")));
		mol2_molecule target = make_mol(tgt_el, tgt_bonds);

		std::vector<std::vector<int> > matches = find_subgraph_matches(q, target, MATCH_ELEMENT_CONNECTIVITY);
		std::cout << "    naphthalene core in substituted target matches = " << matches.size() << "\n";
		check(!matches.empty(), "sub-fragment: fused bicyclic core is found inside a larger molecule");
		bool right_size = !matches.empty() && matches[0].size() == 10;
		check(right_size, "sub-fragment: match covers exactly the 10 query atoms");
		// Naphthalene automorphism group has order 4 (D2h on the graph).
		check(matches.size() == 4, "symmetry: naphthalene core has 4 automorphisms");
	}

	// --- Test 5: RMSD selection over a genuinely symmetric scaffold ---
	// A para-disubstituted benzene (both substituents = N, so the scaffold graph is
	// genuinely symmetric) with UNEQUAL para-arm lengths, so the substituent-swapping
	// automorphism is geometrically WRONG. The analog B is a rigid copy of A written
	// in reversed atom order, which makes the naive first-enumerated match the wrong
	// (swapped) labeling; only the lowest-RMSD selection recovers RMSD ~ 0.
	{
		const fl R = 1.4;
		std::vector<vec> A(8);
		for (int k = 0; k < 6; ++k)
			A[k] = vec(R * std::cos(k * 3.14159265358979 / 3.0),
			           R * std::sin(k * 3.14159265358979 / 3.0), 0.0);
		A[6] = vec(R + 1.0, 0.0, 0.0);   // N on C0, short arm (1.0)
		A[7] = vec(-(R + 2.8), 0.0, 0.0); // N on C3 (para), long arm (2.8)
		std::vector<std::string> el; for (int i = 0; i < 6; ++i) el.push_back("C"); el.push_back("N"); el.push_back("N");
		std::vector<std::pair<std::pair<int,int>, std::string> > bonds;
		for (int i = 0; i < 6; ++i) bonds.push_back(std::make_pair(std::make_pair(i, (i+1)%6), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(0, 6), std::string("1")));
		bonds.push_back(std::make_pair(std::make_pair(3, 7), std::string("1")));

		mol2_molecule molA = make_mol_xyz(el, A, bonds);

		// B = rigid copy of A, atoms and bonds re-indexed in reverse order.
		std::vector<vec> Bc(8);
		std::vector<std::string> elB(8);
		for (int i = 0; i < 8; ++i) { Bc[i] = rigid_move(A[7 - i]); elB[i] = el[7 - i]; }
		std::vector<std::pair<std::pair<int,int>, std::string> > bondsB;
		for (sz i = 0; i < bonds.size(); ++i)
			bondsB.push_back(std::make_pair(std::make_pair(7 - bonds[i].first.first, 7 - bonds[i].first.second), bonds[i].second));
		mol2_molecule molB = make_mol_xyz(elB, Bc, bondsB);

		query_graph q = query_graph_from_mol2(molA); // scaffold == the shared core

		std::vector<std::vector<int> > mA = find_subgraph_matches(q, molA, MATCH_ELEMENT_CONNECTIVITY);
		std::vector<std::vector<int> > mB = find_subgraph_matches(q, molB, MATCH_ELEMENT_CONNECTIVITY);
		std::cout << "    para-disubstituted benzene matches: A=" << mA.size() << " B=" << mB.size() << "\n";
		check(mA.size() > 1 && mB.size() > 1, "symmetry: genuinely symmetric scaffold yields multiple matches");

		// Reference scaffold coords = A in query order (A's first match).
		std::vector<vec> refCoords;
		for (sz i = 0; i < mA[0].size(); ++i) refCoords.push_back(molA.atoms[mA[0][i]].coord);

		fl first_rmsd = match_rmsd(molB, mB[0], refCoords);
		fl best = 1e30, worst = 0;
		for (sz m = 0; m < mB.size(); ++m) {
			fl r = match_rmsd(molB, mB[m], refCoords);
			if (r < best) best = r;
			if (r > worst) worst = r;
		}
		std::cout << "    first-match RMSD = " << first_rmsd
		          << " A ; best = " << best << " A ; worst = " << worst << " A\n";
		check(first_rmsd > 0.5, "selection: naive first-match labeling is geometrically wrong (RMSD > 0.5 A)");
		check(worst > 0.5, "selection: a geometrically wrong labeling exists among the matches");
		check(best < 0.05, "selection: lowest-RMSD match recovers the alignment (RMSD ~ 0)");
	}

	// --- Test 6: partial-scaffold match for near-scaffold clusters (audit finding C-1) ---
	{
		std::vector<std::string> ten_c(10, "C");
		std::vector<std::pair<std::pair<int,int>, std::string> > bonds;
		int ringA[6] = {0, 1, 2, 3, 4, 5};
		for (int i = 0; i < 6; ++i)
			bonds.push_back(std::make_pair(std::make_pair(ringA[i], ringA[(i+1)%6]), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(1, 6), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(6, 7), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(7, 8), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(8, 9), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(9, 0), std::string("ar")));
		mol2_molecule naph = make_mol(ten_c, bonds);
		query_graph q = query_graph_from_mol2(naph);

		// Analog replaces peripheral atom 8 with N (quinolinic near-scaffold: 9/10 atoms match).
		std::vector<std::string> quin_el(ten_c);
		quin_el[8] = "N";
		mol2_molecule quin = make_mol(quin_el, bonds);

		std::vector<std::vector<int> > full = find_subgraph_matches(q, quin, MATCH_ELEMENT_CONNECTIVITY);
		sz matched_out = 0;
		std::vector<std::vector<int> > part = find_partial_subgraph_matches(q, quin, MATCH_ELEMENT_CONNECTIVITY, 7, matched_out);
		check(full.empty() && !part.empty() && matched_out >= 8,
		      "partial-scaffold: near-scaffold analog (9/10 shared core) found by find_partial_subgraph_matches");
	}

	// Match the ordered 10-atom rigid core produced by --cluster_ligands
	// on two copies of the checked-in BACE_1 ligand. Change only C27's type.
	if (argc != 2) {
		check(false, "BACE_1 regression needs the path to BACE_1_ligand.mol2");
	} else {
		mol2_molecule analog = read_mol2(argv[1]);
		const std::vector<std::string> names{
			"C26", "C27", "C28", "C30", "C31", "C33", "C34", "C44", "N1", "N25"
		};
		std::vector<int> core_index(analog.atoms.size(), -1);
		mol2_molecule core;
		for (const auto& name : names) {
			auto atom = std::find_if(analog.atoms.begin(), analog.atoms.end(),
			                         [&](const mol2_atom& a) { return a.name == name; });
			if (atom == analog.atoms.end()) {
				check(false, "BACE_1 fixture lacks core atom " + name);
				return 1;
			}
			core_index[atom - analog.atoms.begin()] = core.atoms.size();
			core.atoms.push_back(*atom);
			if (name == "C27") {
				check(atom->sybyl == "C.ar", "BACE_1 C27 begins as an aromatic carbon");
				atom->sybyl = "N.ar";
				atom->element = "N";
			}
		}
		for (auto bond : analog.bonds) {
			bond.a = core_index[bond.a];
			bond.b = core_index[bond.b];
			if (bond.a >= 0 && bond.b >= 0)
				core.bonds.push_back(bond);
		}
		core.build_adjacency();
		const query_graph q = query_graph_from_mol2(core);
		check(find_subgraph_matches(q, analog, MATCH_ELEMENT_CONNECTIVITY).empty(),
		      "BACE_1 C27->N.ar has no complete match");
		sz matched = 0;
		auto mappings = find_partial_subgraph_matches(q, analog, MATCH_ELEMENT_CONNECTIVITY, 7, matched);
		check(!mappings.empty() && matched == 8,
		      "BACE_1 C27->N.ar passes the 0.7 threshold with an 8/10 maximum");
		check(find_partial_subgraph_matches(q, analog, MATCH_ELEMENT_CONNECTIVITY, 9, matched).empty()
		      && matched == 8, "BACE_1 below-threshold result preserves the actual maximum");
		mappings = find_partial_subgraph_matches(q, analog, MATCH_STRICT_BONDS, 7, matched);
		check(!mappings.empty() && matched == 7,
		      "BACE_1 C27->N.ar also passes the 0.7 threshold with strict bonds (7/10)");
	}

	std::cout << "\n" << (failures == 0 ? "OVERALL: PASS" : "OVERALL: FAIL") << "\n";
	return failures == 0 ? 0 : 1;
}
