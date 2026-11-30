// Standalone unit test for cluster.cpp (--cluster_ligands). Build:
//   g++ -std=c++14 -I src/lib src/lib/cluster_test.cpp src/lib/cluster.cpp \
//       src/lib/mol2.cpp src/lib/subgraph_match.cpp src/lib/kabsch.cpp -o cluster_test
//   ./cluster_test [work_dir]        (work_dir defaults to a fresh mkdtemp)
//
// WHY THIS FILE EXISTS. cluster.cpp is 549 lines, it decides the data set of the
// whole study (which ligands form a series and which rigid core is shipped as the
// tether template), and until now NOTHING tested it: the W6 audit read it by hand
// and found two real properties that no test pinned (HEADLINE §10 rows 21 and 22).
// Every helper in cluster.cpp is `static`, so the only honest way in is through the
// public entry point `run_cluster_ligands` with real files -- which is also how the
// pipeline calls it.
//
// The inputs are synthesized here rather than read from the data set, so the test
// states its own expectations and cannot drift with the data. Coordinates are
// schematic (cluster.cpp's decisions are graph-theoretic: ring perception, Murcko
// pruning, VF2 matching and bond-order bookkeeping -- it reads `coord` only when
// writing a core file out), so the molecules are topologically faithful and
// geometrically approximate. That is stated rather than hidden.
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <unistd.h>
#include "cluster.h"

static int failures = 0;
static int known_open = 0;

static void check(bool ok, const std::string& what) {
	std::cout << (ok ? "  PASS " : "  FAIL ") << what << "\n";
	if (!ok) ++failures;
}

// A property the audit recorded as OPEN: it is pinned so a future change shows up,
// but it does not fail the suite (same convention as tether_boundary_test.cpp).
static void check_known(bool ok, const std::string& what, const std::string& finding) {
	if (ok) {
		std::cout << "  PASS " << what << "  (" << finding << " appears FIXED -- update TESTING.md)\n";
	} else {
		std::cout << "  OPEN " << what << "  (known audit finding " << finding << ", not a regression)\n";
		++known_open;
	}
}

// ---------------------------------------------------------------------------
// A minimal Tripos mol2 builder. Atom ids are 1-based, as in the format.
// ---------------------------------------------------------------------------
struct mol_builder {
	std::string name;
	std::vector<std::string> sybyl;
	std::vector<double> x, y, z;
	std::vector<int> ba, bb;
	std::vector<std::string> bt;

	explicit mol_builder(const std::string& n) : name(n) {}

	int add(const char* syb, double px, double py, double pz) {
		sybyl.push_back(syb); x.push_back(px); y.push_back(py); z.push_back(pz);
		return (int)sybyl.size();   // 1-based id
	}
	void bond(int a, int b, const char* type) {
		ba.push_back(a); bb.push_back(b); bt.push_back(type);
	}
	// A six-membered aromatic ring centred at (cx, cy, 0). `first` types atom 0
	// (so a pyridine ring is the same call with "N.ar"). Returns the six ids.
	std::vector<int> ring(double cx, double cy, const char* first = "C.ar") {
		std::vector<int> id;
		for (int i = 0; i < 6; ++i) {
			double a = i * (M_PI / 3.0);
			id.push_back(add(i == 0 ? first : "C.ar",
			                 cx + 1.39 * std::cos(a), cy + 1.39 * std::sin(a), 0.0));
		}
		for (int i = 0; i < 6; ++i) bond(id[i], id[(i + 1) % 6], "ar");
		return id;
	}
	std::string text() const {
		std::ostringstream s;
		s << "@<TRIPOS>MOLECULE\n" << name << "\n"
		  << sybyl.size() << " " << ba.size() << " 0 0 0\nSMALL\nNO_CHARGES\n"
		  << "@<TRIPOS>ATOM\n";
		for (size_t i = 0; i < sybyl.size(); ++i) {
			char buf[256];
			std::snprintf(buf, sizeof buf, "%7zu %-6s %12.4f %9.4f %9.4f %-6s 1 <0> 0.0000\n",
			              i + 1, sybyl[i].substr(0, sybyl[i].find('.')).c_str(),
			              x[i], y[i], z[i], sybyl[i].c_str());
			s << buf;
		}
		s << "@<TRIPOS>BOND\n";
		for (size_t i = 0; i < ba.size(); ++i) {
			char buf[128];
			std::snprintf(buf, sizeof buf, "%6zu %4d %4d %s\n", i + 1, ba[i], bb[i], bt[i].c_str());
			s << buf;
		}
		return s.str();
	}
};

// --- the molecules -------------------------------------------------------------
// A benzene ring plus a terminal alkyl tail. The tail is pruned by the Murcko
// reduction, so toluene and ethylbenzene must land in ONE cluster with a 6-atom core.
static std::string alkylbenzene(const std::string& name, int tail, const char* first = "C.ar") {
	mol_builder m(name);
	std::vector<int> r = m.ring(0, 0, first);
	int prev = r[0];
	for (int i = 0; i < tail; ++i) {
		int c = m.add("C.3", 2.9 + 1.3 * i, 0.9 * i, 0.0);
		m.bond(prev, c, "1"); prev = c;
	}
	return m.text();
}

// Two aromatic rings joined by ONE single, non-ring, non-aromatic bond: the biphenyl
// case that row 21 is about. Core = 12 atoms, and `core_is_rigid` must call it 0.
static std::string biphenyl(const std::string& name, int tail) {
	mol_builder m(name);
	std::vector<int> a = m.ring(0, 0);
	std::vector<int> b = m.ring(4.28, 0);
	m.bond(a[0], b[3], "1");           // the central biaryl bond
	int prev = a[3];
	for (int i = 0; i < tail; ++i) {   // terminal tail: pruned, keeps the two inputs distinct
		int c = m.add("C.3", -2.9 - 1.3 * i, 0.9 * i, 0.0);
		m.bond(prev, c, "1"); prev = c;
	}
	return m.text();
}

// Two aromatic rings bridged by an sp3 CH2: `rigid_subcore` must DROP the bridge and
// return the largest connected non-sp3 component (one ring, 6 atoms).
static std::string diphenylmethane(const std::string& name, int tail) {
	mol_builder m(name);
	std::vector<int> a = m.ring(0, 0);
	int ch2 = m.add("C.3", 2.70, 0.90, 0.0);
	std::vector<int> b = m.ring(5.40, 0);
	m.bond(a[0], ch2, "1");
	m.bond(ch2, b[3], "1");
	int prev = a[3];
	for (int i = 0; i < tail; ++i) {
		int c = m.add("C.3", -2.9 - 1.3 * i, 0.9 * i, 0.0);
		m.bond(prev, c, "1"); prev = c;
	}
	return m.text();
}

// Naphthalene: a peripheral 10-cycle plus one cross bond, which perceives as two
// fused six-rings. Used for the `--sim` path: benzene(6) inside naphthalene(10) is a
// shared-core fraction of 6/10 = 0.6 exactly.
static std::string alkylnaphthalene(const std::string& name, int tail) {
	mol_builder m(name);
	std::vector<int> p;
	for (int i = 0; i < 10; ++i) {
		double a = i * (2.0 * M_PI / 10.0);
		p.push_back(m.add("C.ar", 2.4 * std::cos(a), 2.4 * std::sin(a), 0.0));
	}
	for (int i = 0; i < 10; ++i) m.bond(p[i], p[(i + 1) % 10], "ar");
	m.bond(p[0], p[5], "ar");          // fusion bond -> two 6-rings
	int prev = p[2];
	for (int i = 0; i < tail; ++i) {
		int c = m.add("C.3", 4.0 + 1.3 * i, 1.0 * i, 0.0);
		m.bond(prev, c, "1"); prev = c;
	}
	return m.text();
}

// Acyclic: no ring, so no Murcko core -- must be reported as an unclustered singleton.
static std::string ethane(const std::string& name) {
	mol_builder m(name);
	int a = m.add("C.3", 0, 0, 0), b = m.add("C.3", 1.53, 0, 0);
	m.bond(a, b, "1");
	return m.text();
}

// --- plumbing ------------------------------------------------------------------
static std::string WORK;

static std::string write_db(const std::string& stem, const std::vector<std::string>& mols) {
	const std::string path = WORK + "/" + stem + ".mol2";
	std::ofstream f(path.c_str());
	for (size_t i = 0; i < mols.size(); ++i) f << mols[i];
	f.close();
	return path;
}

static std::string slurp(const std::string& path) {
	std::ifstream f(path.c_str());
	std::ostringstream s; s << f.rdbuf();
	return s.str();
}

struct cluster_rec {       // one "# cluster ..." header, parsed
	int id, size, core_atoms, rings, rigid, rigidcore_atoms;
	bool fallback;
	std::string sig;
	std::vector<std::string> members;
	cluster_rec() : id(-1), size(0), core_atoms(0), rings(0), rigid(-1),
	                rigidcore_atoms(-1), fallback(false) {}
};

// Parses clusters.txt. Deliberately independent of the writer: it reads the words
// by name, so a reordering of the header would show up as a parse failure, not a
// silently wrong number.
static std::vector<cluster_rec> parse_clusters(const std::string& path,
                                               std::vector<std::string>* singletons = 0) {
	std::vector<cluster_rec> out;
	std::ifstream f(path.c_str());
	std::string line;
	while (std::getline(f, line)) {
		std::istringstream ls(line);
		std::string w;
		if (line.compare(0, 10, "# cluster ") == 0) {
			cluster_rec r;
			ls >> w >> w;              // "#" "cluster"
			ls >> r.id;
			while (ls >> w) {
				if      (w == "size")             ls >> r.size;
				else if (w == "core_atoms")       ls >> r.core_atoms;
				else if (w == "rings")            ls >> r.rings;
				else if (w == "rigid")            ls >> r.rigid;
				else if (w == "rigidcore_atoms")  ls >> r.rigidcore_atoms;
				else if (w == "(fallback=full_core)") r.fallback = true;
				else if (w == "sig")              ls >> r.sig;
			}
			out.push_back(r);
		} else if (line.compare(0, 7, "member ") == 0 && !out.empty()) {
			ls >> w >> w; out.back().members.push_back(w);
		} else if (line.compare(0, 10, "singleton ") == 0 && singletons) {
			ls >> w >> w; singletons->push_back(w);
		}
	}
	return out;
}

// Runs one clustering. `sim` < 1.0 enables near-scaffold merging.
static std::vector<cluster_rec> run(const std::string& stem,
                                    const std::vector<std::string>& mols,
                                    double sim = 1.0, bool rigid_core = true,
                                    int min_core = 3, int max_core = 64,
                                    std::vector<std::string>* singletons = 0,
                                    std::string* core_dir_out = 0) {
	cluster_options o;
	o.database     = write_db(stem, mols);
	o.out_clusters = WORK + "/" + stem + "_clusters.txt";
	o.core_dir     = WORK + "/" + stem + "_cores";
	o.min_core = min_core; o.max_core = max_core;
	o.sim = sim; o.strict_bonds = false; o.rigid_core = rigid_core;
	if (core_dir_out) *core_dir_out = o.core_dir;
	// cluster.cpp writes a summary to stdout; keep the test output readable.
	std::ostringstream sink;
	std::streambuf* old = std::cout.rdbuf(sink.rdbuf());
	const int rc = run_cluster_ligands(o);
	std::cout.rdbuf(old);
	if (rc != 0) {
		std::cout << "    run_cluster_ligands returned " << rc << " for " << stem << "\n";
		++failures;
	}
	return parse_clusters(o.out_clusters, singletons);
}

static int atom_count_in_mol2(const std::string& path) {
	std::ifstream f(path.c_str());
	std::string line; bool in_atoms = false; int n = 0;
	while (std::getline(f, line)) {
		if (line.compare(0, 9, "@<TRIPOS>") == 0) { in_atoms = (line.find("ATOM") != std::string::npos); continue; }
		if (in_atoms && !line.empty()) ++n;
	}
	return n;
}

int main(int argc, char* argv[]) {
	std::cout << "cluster_test -- cluster.cpp (--cluster_ligands)\n\n";

	if (argc > 1) {
		WORK = argv[1];
	} else {
		char tmpl[] = "/tmp/cluster_test.XXXXXX";
		const char* d = mkdtemp(tmpl);
		if (!d) { std::cout << "  FAIL cannot create a work directory\n"; return 1; }
		WORK = d;
	}

	// -- 1. the basic contract: one scaffold, one cluster -----------------------
	std::cout << "1. shared scaffold -> one cluster, terminal tails pruned\n";
	{
		std::vector<std::string> db;
		db.push_back(alkylbenzene("toluene", 1));
		db.push_back(alkylbenzene("ethylbenzene", 2));
		std::vector<cluster_rec> c = run("t1", db);
		check(c.size() == 1, "two alkylbenzenes form exactly one cluster");
		if (c.size() == 1) {
			check(c[0].size == 2,       "cluster size is 2");
			check(c[0].core_atoms == 6, "core is the 6-atom ring (the alkyl tails are pruned)");
			check(c[0].rings == 1,      "one ring system");
			check(c[0].rigid == 1,      "a bare benzene core is reported rigid");
			check(c[0].members.size() == 2 &&
			      c[0].members[0] == "toluene" && c[0].members[1] == "ethylbenzene",
			      "both members are listed, in input order");
		}
	}

	// -- 2. row 21: the shipped rigidity definition is about BONDS --------------
	std::cout << "\n2. biaryl core -> `rigid 0` (HEADLINE §10 row 21's definition)\n";
	{
		std::vector<std::string> db;
		db.push_back(biphenyl("biphenyl_a", 1));
		db.push_back(biphenyl("biphenyl_b", 2));
		std::vector<cluster_rec> c = run("t2", db);
		check(c.size() == 1 && c[0].size == 2, "two biphenyls form one cluster of 2");
		if (c.size() == 1) {
			check(c[0].core_atoms == 12, "core keeps both rings (12 atoms)");
			check(c[0].rings == 2,       "two ring systems");
			check(c[0].rigid == 0,
			      "the central single bond makes the core NON-rigid -- this is the "
			      "property row 21 reported and row 24 kept");
			// The rigid sub-core drops sp3 atoms only, so a biaryl core survives whole:
			// that is exactly why `rigid_subcore` does not make a core rigid.
			check(c[0].rigidcore_atoms == 12,
			      "rigid_subcore does NOT remove the biaryl bond (it only drops sp3 atoms), "
			      "so the emitted 'rigid core' is still non-rigid");
		}
	}

	// -- 3. rigid_subcore actually drops an sp3 bridge --------------------------
	std::cout << "\n3. sp3-bridged core -> rigid sub-core is the largest non-sp3 component\n";
	{
		std::vector<std::string> db;
		db.push_back(diphenylmethane("dpm_a", 1));
		db.push_back(diphenylmethane("dpm_b", 2));
		std::string cdir;
		std::vector<cluster_rec> c = run("t3", db, 1.0, true, 3, 64, 0, &cdir);
		check(c.size() == 1 && c[0].size == 2, "two diphenylmethanes form one cluster of 2");
		if (c.size() == 1) {
			check(c[0].core_atoms == 13, "core = ring + sp3 bridge + ring (13 atoms)");
			check(c[0].rigid == 0,       "two rotatable bonds -> non-rigid");
			check(c[0].rigidcore_atoms == 6,
			      "rigid sub-core = one ring (6 atoms): the sp3 bridge is dropped");
			check(!c[0].fallback, "no fallback: 6 >= min_core");
			std::ostringstream fn; fn << cdir << "/cluster_0_rigidcore.mol2";
			check(atom_count_in_mol2(fn.str()) == 6,
			      "the written cluster_0_rigidcore.mol2 really has 6 atoms");
			std::ostringstream cf; cf << cdir << "/cluster_0_core.mol2";
			check(atom_count_in_mol2(cf.str()) == 13,
			      "the written cluster_0_core.mol2 has the full 13-atom core");
		}
	}

	// -- 4. element identity is part of the scaffold key -----------------------
	std::cout << "\n4. benzene and pyridine cores do NOT merge at sim = 1.0\n";
	{
		std::vector<std::string> db;
		db.push_back(alkylbenzene("toluene", 1));
		db.push_back(alkylbenzene("ethylbenzene", 2));
		db.push_back(alkylbenzene("methylpyridine", 1, "N.ar"));
		db.push_back(alkylbenzene("ethylpyridine", 2, "N.ar"));
		std::vector<cluster_rec> c = run("t4", db);
		check(c.size() == 2, "two clusters, not one of four");
		bool sizes_ok = (c.size() == 2 && c[0].size == 2 && c[1].size == 2);
		check(sizes_ok, "each cluster holds its own two members");
		bool sig_differ = (c.size() == 2 && c[0].sig != c[1].sig);
		check(sig_differ, "the core signatures differ (N is in the key)");
	}

	// -- 5. the --sim path: shared_core_fraction is shared/BIGGER --------------
	std::cout << "\n5. `--sim`: benzene inside naphthalene scores 6/10 = 0.6\n";
	{
		std::vector<std::string> db;
		db.push_back(alkylbenzene("toluene", 1));
		db.push_back(alkylbenzene("ethylbenzene", 2));
		db.push_back(alkylnaphthalene("methylnaphthalene", 1));
		db.push_back(alkylnaphthalene("ethylnaphthalene", 2));
		std::vector<cluster_rec> strict = run("t5a", db, 1.0);
		check(strict.size() == 2, "sim = 1.0 keeps benzene and naphthalene apart");
		std::vector<cluster_rec> loose = run("t5b", db, 0.6);
		check(loose.size() == 1 && loose[0].size == 4,
		      "sim = 0.6 merges them (6/10 >= 0.6), giving one cluster of 4");
		std::vector<cluster_rec> between = run("t5c", db, 0.7);
		check(between.size() == 2,
		      "sim = 0.7 does not merge: the denominator is the BIGGER core, "
		      "so containment alone is not similarity");
	}

	// -- 6. gates: acyclic and out-of-range cores are reported, not dropped ----
	std::cout << "\n6. un-clusterable inputs are reported with a reason\n";
	{
		std::vector<std::string> db;
		db.push_back(alkylbenzene("toluene", 1));
		db.push_back(alkylbenzene("ethylbenzene", 2));
		db.push_back(ethane("ethane"));
		std::vector<std::string> single;
		std::vector<cluster_rec> c = run("t6", db, 1.0, true, 3, 64, &single);
		check(c.size() == 1 && c[0].size == 2, "the ring pair still clusters");
		check(single.size() == 1 && single[0] == "ethane",
		      "the acyclic molecule is listed as an unclustered singleton, with a reason");
		// max_core below the core size must exclude the pair, and say so.
		std::vector<std::string> single2;
		std::vector<cluster_rec> c2 = run("t6b", db, 1.0, true, 3, 5, &single2);
		check(c2.empty(), "max_core = 5 excludes the 6-atom core: no cluster survives");
		check(single2.size() == 3, "all three inputs are listed as singletons with reasons");
	}

	// -- 7. determinism, and the input-order dependence of row 22 -------------
	std::cout << "\n7. determinism, and the representative's dependence on input order\n";
	{
		std::vector<std::string> ab, ba;
		ab.push_back(alkylbenzene("toluene", 1));
		ab.push_back(alkylbenzene("ethylbenzene", 2));
		ba.push_back(alkylbenzene("ethylbenzene", 2));
		ba.push_back(alkylbenzene("toluene", 1));

		run("t7a", ab);
		const std::string first = slurp(WORK + "/t7a_clusters.txt");
		run("t7a2", ab);
		std::string again = slurp(WORK + "/t7a2_clusters.txt");
		// The header line names the database path, which differs by design.
		const std::string::size_type nl1 = first.find('\n'), nl2 = again.find('\n');
		check(nl1 != std::string::npos && nl2 != std::string::npos &&
		      first.substr(nl1) == again.substr(nl2),
		      "same input, same output (deterministic below the database-name line)");

		std::vector<cluster_rec> r_ab = parse_clusters(WORK + "/t7a_clusters.txt");
		std::vector<cluster_rec> r_ba = run("t7b", ba);
		bool same_members = (r_ab.size() == 1 && r_ba.size() == 1 &&
		                     r_ab[0].members.size() == 2 && r_ba[0].members.size() == 2);
		check(same_members, "reordering the database does not change WHICH ligands cluster");
		// The representative is mem[0], i.e. the first member in input order, and the
		// shipped core mol2 is derived from it. With isomorphic cores the atom count is
		// stable, but the identity of the representative is not: that is row 22.
		bool repr_stable = same_members && r_ab[0].members[0] == r_ba[0].members[0];
		check_known(repr_stable,
		            "the cluster representative (and so the emitted core file) is "
		            "independent of database order",
		            "HEADLINE §10 row 22 -- glob order decides the data set");
	}

	std::cout << "\n" << (failures == 0 ? "OVERALL: PASS" : "OVERALL: FAIL");
	if (known_open) std::cout << "   (" << known_open << " known-open finding(s) pinned)";
	std::cout << "\n";
	return failures == 0 ? 0 : 1;
}
