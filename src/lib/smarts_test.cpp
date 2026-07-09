// Standalone unit test for smarts.cpp (the restricted SMARTS front-end). Build:
//   g++ -std=c++11 -I src/lib src/lib/smarts_test.cpp src/lib/smarts.cpp \
//       src/lib/subgraph_match.cpp src/lib/mol2.cpp src/lib/kabsch.cpp -o smarts_test
#include <iostream>
#include <string>
#include <vector>
#include <cmath>
#include "smarts.h"
#include "subgraph_match.h"
#include "kabsch.h"

static int failures = 0;
static void check(bool ok, const std::string& msg) {
	std::cout << (ok ? "  PASS " : "  FAIL ") << msg << "\n";
	if (!ok) ++failures;
}

// Parses `sm` and returns its query_graph; on unexpected throw, records a failure.
static bool parses(const std::string& sm, query_graph& out) {
	try { out = parse_smarts(sm); return true; }
	catch (const std::exception& e) { std::cout << "    (threw: " << e.what() << ")\n"; return false; }
}

// Asserts that parsing `sm` throws (out-of-scope / malformed).
static void check_error(const std::string& sm, const std::string& label) {
	bool threw = false;
	std::string what;
	try { parse_smarts(sm); }
	catch (const std::exception& e) { threw = true; what = e.what(); }
	check(threw, "error: " + label + " (" + sm + ")");
}

// --- mol2 builders (mirrors the subgraph_match_test helpers) ---
static mol2_molecule make_mol(const std::vector<std::string>& elements,
                              const std::vector<std::string>& sybyls,
                              const std::vector<std::pair<std::pair<int,int>, std::string> >& bonds) {
	mol2_molecule m;
	for (sz i = 0; i < elements.size(); ++i) {
		mol2_atom a;
		a.id = (int)i + 1; a.name = elements[i]; a.coord = vec(0,0,0);
		a.sybyl = sybyls[i]; a.element = elements[i]; a.raw_line = 0;
		m.atoms.push_back(a);
	}
	for (sz i = 0; i < bonds.size(); ++i) {
		mol2_bond b;
		b.a = bonds[i].first.first; b.b = bonds[i].first.second; b.type = bonds[i].second;
		b.aromatic = (b.type == "ar");
		b.order = (b.type=="1")?1:(b.type=="2")?2:(b.type=="3")?3:(b.type=="am")?1:0;
		m.bonds.push_back(b);
	}
	m.build_adjacency();
	return m;
}

// An aromatic 6-ring of the given elements (all atoms sybyl "<E>.ar", all bonds "ar").
static mol2_molecule aromatic_ring(const std::vector<std::string>& el) {
	std::vector<std::string> syb;
	for (sz i = 0; i < el.size(); ++i) syb.push_back(el[i] + ".ar");
	std::vector<std::pair<std::pair<int,int>, std::string> > bonds;
	int n = (int)el.size();
	for (int i = 0; i < n; ++i) bonds.push_back(std::make_pair(std::make_pair(i,(i+1)%n), std::string("ar")));
	return make_mol(el, syb, bonds);
}

int main() {
	// ============ (a) primitive parsing -> correct predicates ============
	std::cout << "== (a) primitive parsing ==\n";
	{
		query_graph q;
		check(parses("C", q) && q.atoms.size()==1 && q.atoms[0].element=="C" && q.atoms[0].arom==AROM_ALIPHATIC,
		      "aliphatic 'C' -> element C, aliphatic");
		check(parses("c", q) && q.atoms[0].element=="C" && q.atoms[0].arom==AROM_AROMATIC,
		      "aromatic 'c' -> element C, aromatic");
		check(parses("Cl", q) && q.atoms.size()==1 && q.atoms[0].element=="Cl",
		      "two-letter 'Cl' -> element Cl");
		check(parses("*", q) && q.atoms[0].element=="*",
		      "'*' -> any element");
		check(parses("[#6]", q) && q.atoms[0].element=="C" && q.atoms[0].arom==AROM_ANY,
		      "[#6] -> element C, aromaticity any");
		check(parses("[n]", q) && q.atoms[0].element=="N" && q.atoms[0].arom==AROM_AROMATIC,
		      "[n] -> aromatic N");
		check(parses("[nH]", q) && q.atoms[0].element=="N" && q.atoms[0].arom==AROM_AROMATIC && q.atoms[0].hcount==1,
		      "[nH] -> aromatic N, hcount 1");
		check(parses("[R]", q) && q.atoms[0].ring==RING_REQUIRED,
		      "[R] -> ring required");
		check(parses("[r]", q) && q.atoms[0].ring==RING_REQUIRED,
		      "[r] -> ring required");
		check(parses("[N+]", q) && q.atoms[0].element=="N" && q.atoms[0].charge_set && q.atoms[0].charge==1,
		      "[N+] -> aliphatic N, charge +1");
		check(parses("[O-]", q) && q.atoms[0].element=="O" && q.atoms[0].charge_set && q.atoms[0].charge==-1,
		      "[O-] -> aliphatic O, charge -1");
	}
	{
		// bonds
		query_graph q;
		check(parses("CC", q) && q.bonds.size()==1 && q.bonds[0].pred==BPRED_SINGLE_OR_AROMATIC,
		      "default bond -> single-or-aromatic");
		check(parses("C-C", q) && q.bonds[0].pred==BPRED_SINGLE, "'-' -> single");
		check(parses("C=C", q) && q.bonds[0].pred==BPRED_DOUBLE, "'=' -> double");
		check(parses("C#C", q) && q.bonds[0].pred==BPRED_TRIPLE, "'#' -> triple");
		check(parses("c:c", q) && q.bonds[0].pred==BPRED_AROMATIC, "':' -> aromatic");
		check(parses("C~C", q) && q.bonds[0].pred==BPRED_ANY, "'~' -> any");
	}
	{
		// structure: branches + ring closures (single and %nn)
		query_graph q;
		check(parses("C1CCCCC1", q) && q.atoms.size()==6 && q.bonds.size()==6,
		      "ring-closure digit closes a 6-ring (6 atoms, 6 bonds)");
		check(parses("C(C)C", q) && q.atoms.size()==3 && q.bonds.size()==2,
		      "branch ( ) -> 3 atoms, 2 bonds off the central atom");
		check(parses("C%12CCCCC%12", q) && q.atoms.size()==6 && q.bonds.size()==6,
		      "two-digit %nn ring closure");
	}

	// ============ (a) out-of-scope constructs error clearly ============
	std::cout << "== (a) out-of-scope errors ==\n";
	check_error("[C&R]",        "logical AND '&'");
	check_error("[C,N]",        "logical OR ','");
	check_error("[C;R]",        "logical low-precedence ';'");
	check_error("[!C]",         "negation '!'");
	check_error("[$(CC)]",      "recursive SMARTS '$(...)'");
	check_error("[C:1]",        "atom map ':1'");
	check_error("C>>C",         "reaction '>>'");
	check_error("[CH3]",        "H-count other than [nH]");
	check_error("F/C=C/F",      "directional bonds '/'");
	check_error("C.C",          "disconnected '.'");
	check_error("C1CC",         "unclosed ring digit");
	check_error("C(CC",         "unbalanced '('");
	check_error("CC)",          "unbalanced ')'");
	check_error("[Zz]",         "unknown element in bracket");
	check_error("[#999]",       "unknown atomic number");

	// ============ (c) aromatic vs aliphatic discrimination ============
	std::cout << "== (c) aromatic / aliphatic matching ==\n";
	{
		std::vector<std::string> six_c(6, "C");
		mol2_molecule benzene = aromatic_ring(six_c);

		query_graph arom = parse_smarts("c1ccccc1");
		std::vector<std::vector<int> > m1 = find_subgraph_matches(arom, benzene, MATCH_ELEMENT_CONNECTIVITY);
		std::cout << "    aromatic c1ccccc1 -> benzene matches = " << m1.size() << "\n";
		check(m1.size() == 12, "aromatic SMARTS matches benzene (12 automorphisms)");

		query_graph aliph = parse_smarts("C1CCCCC1");
		std::vector<std::vector<int> > m2 = find_subgraph_matches(aliph, benzene, MATCH_ELEMENT_CONNECTIVITY);
		std::cout << "    aliphatic C1CCCCC1 -> benzene matches = " << m2.size() << "\n";
		check(m2.empty(), "aliphatic SMARTS does NOT match aromatic ring");

		// pyridine SMARTS matches pyridine but not benzene (element discrimination)
		std::vector<std::string> pyr; pyr.push_back("N"); for (int i=0;i<5;++i) pyr.push_back("C");
		mol2_molecule pyridine = aromatic_ring(pyr);
		query_graph pq = parse_smarts("c1ccncc1");
		check(!find_subgraph_matches(pq, pyridine, MATCH_ELEMENT_CONNECTIVITY).empty(),
		      "aromatic n-containing SMARTS matches pyridine");
		check(find_subgraph_matches(pq, benzene, MATCH_ELEMENT_CONNECTIVITY).empty(),
		      "n-containing SMARTS does NOT match benzene");
	}

	// ============ (c) ring-membership predicate ============
	std::cout << "== (c) ring predicate ==\n";
	{
		// toluene-like: aromatic 6-ring + one exocyclic aliphatic C on atom 0
		std::vector<std::string> el(6, "C"); el.push_back("C");
		std::vector<std::string> syb; for (int i=0;i<6;++i) syb.push_back("C.ar"); syb.push_back("C.3");
		std::vector<std::pair<std::pair<int,int>, std::string> > bonds;
		for (int i=0;i<6;++i) bonds.push_back(std::make_pair(std::make_pair(i,(i+1)%6), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(0,6), std::string("1")));
		mol2_molecule tol = make_mol(el, syb, bonds);

		// [cR] matches only ring aromatic carbons; the exocyclic carbon (atom 6) must be excluded.
		query_graph rq = parse_smarts("[cR]");
		std::vector<std::vector<int> > rm = find_subgraph_matches(rq, tol, MATCH_ELEMENT_CONNECTIVITY);
		bool all_ring = !rm.empty();
		for (sz k = 0; k < rm.size(); ++k) if (rm[k][0] == 6) all_ring = false;
		check(all_ring, "[cR] matches only ring carbons (excludes the exocyclic C)");

		query_graph anyc = parse_smarts("[#6]");
		size_t n_any = find_subgraph_matches(anyc, tol, MATCH_ELEMENT_CONNECTIVITY).size();
		size_t n_ring = rm.size();
		std::cout << "    [#6] matches = " << n_any << " ; [cR] matches = " << n_ring << "\n";
		check(n_any == 7 && n_ring == 6, "[#6] hits all 7 carbons; [cR] hits only the 6 ring carbons");
	}

	// ============ (d) symmetry: multiple matches + lowest-RMSD selection ============
	std::cout << "== (d) symmetry + RMSD selection via SMARTS ==\n";
	{
		// Para-disubstituted benzene with N substituents and UNEQUAL para arms, so the
		// substituent-swapping automorphism is geometrically wrong (as in Stage 1's
		// symmetry test, but here the scaffold comes from a SMARTS).
		const double R = 1.4;
		std::vector<vec> A(8);
		for (int k = 0; k < 6; ++k)
			A[k] = vec(R*std::cos(k*3.14159265358979/3.0), R*std::sin(k*3.14159265358979/3.0), 0.0);
		A[6] = vec(R + 1.0, 0.0, 0.0);
		A[7] = vec(-(R + 2.8), 0.0, 0.0);
		std::vector<std::string> el; for (int i=0;i<6;++i) el.push_back("C"); el.push_back("N"); el.push_back("N");
		std::vector<std::string> syb; for (int i=0;i<6;++i) syb.push_back("C.ar"); syb.push_back("N.3"); syb.push_back("N.3");
		std::vector<std::pair<std::pair<int,int>, std::string> > bonds;
		for (int i=0;i<6;++i) bonds.push_back(std::make_pair(std::make_pair(i,(i+1)%6), std::string("ar")));
		bonds.push_back(std::make_pair(std::make_pair(0,6), std::string("1")));
		bonds.push_back(std::make_pair(std::make_pair(3,7), std::string("1")));

		mol2_molecule molA = make_mol(el, syb, bonds);
		for (sz i=0;i<8;++i) molA.atoms[i].coord = A[i];

		// SMARTS for the symmetric core: benzene ring bearing two aliphatic N's (para).
		query_graph q = parse_smarts("[N]c1ccc([N])cc1");
		std::vector<std::vector<int> > mA = find_subgraph_matches(q, molA, MATCH_ELEMENT_CONNECTIVITY);
		std::cout << "    SMARTS symmetric-core matches in A = " << mA.size() << "\n";
		check(mA.size() >= 2, "symmetric SMARTS returns multiple (symmetry-equivalent) matches");

		// Reference coords = A in the query order of the first match.
		std::vector<vec> ref;
		for (sz i=0;i<mA[0].size();++i) ref.push_back(molA.atoms[mA[0][i]].coord);

		// Build B = rigid copy of A (so the same matches exist), and confirm the
		// lowest-RMSD match recovers ~0 while some match is clearly wrong.
		double best = 1e30, worst = 0.0;
		for (sz m = 0; m < mA.size(); ++m) {
			std::vector<vec> src;
			for (sz i=0;i<mA[m].size();++i) src.push_back(molA.atoms[mA[m][i]].coord);
			rigid_transform tf = kabsch_superpose(src, ref);
			std::vector<vec> moved; for (sz i=0;i<src.size();++i) moved.push_back(tf.apply(src[i]));
			double r = point_set_rmsd(moved, ref);
			if (r < best) best = r; if (r > worst) worst = r;
		}
		std::cout << "    best RMSD = " << best << " ; worst RMSD = " << worst << "\n";
		check(best < 0.05, "lowest-RMSD match recovers the alignment (~0)");
		check(worst > 0.5, "a geometrically wrong labeling exists among the symmetric matches");
	}

	std::cout << "\n" << (failures == 0 ? "OVERALL: PASS" : "OVERALL: FAIL") << "\n";
	return failures == 0 ? 0 : 1;
}
