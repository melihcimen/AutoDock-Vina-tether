// Standalone unit test for prepare_tether.cpp (--prepare_tether). Build:
//   g++ -std=c++14 -I src/lib src/lib/prepare_tether_test.cpp src/lib/prepare_tether.cpp \
//       src/lib/mol2.cpp src/lib/subgraph_match.cpp src/lib/smarts.cpp src/lib/kabsch.cpp \
//       -o prepare_tether_test
//   ./prepare_tether_test [work_dir]      (work_dir defaults to a fresh mkdtemp)
//
// WHY THIS FILE EXISTS. prepare_tether.cpp decides what the restraint anchors: it
// picks the scaffold match, superposes the analog, and writes the `_ref.txt` the
// engine reads. Three audited properties live in it and none had a test:
//   * the SYMMETRY GATE (HEADLINE §10 row 20): on a symmetric core the lowest-RMSD
//     match is arbitrary, and picking it put two `hif2a` analogs ~2.8 A from their
//     own anchors. The gate breaks that tie on substituent context.
//   * PER-LIGAND PARTIAL MATCHING (row 24): the engine does not anchor the whole
//     shipped core; in batch mode it anchors the largest connected partial match
//     above `min_scaffold_frac`, so the anchor count varies per ligand. Measuring
//     anything against the full core instead produces phantom violations.
//   * THRESHOLD INDEPENDENCE of the written files (prepare_tether.h's own comment):
//     `--tether_resolve_tol` / `--tether_ambiguity_tol` may change the DIAGNOSTIC
//     only. benchmark/sweep.sh shares one prep directory across five tolerance
//     values, and that sharing is valid only while this holds.
//
// Inputs are synthesized here, so the test states its own expectations instead of
// inheriting them from the data set. Geometry is exact where it is asserted on
// (rotations and translations are applied in the test, so the correct answer is
// known in closed form).
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <cmath>
#include <cstdlib>
#include <cstdio>
#include <unistd.h>
#include "prepare_tether.h"
#include "mol2.h"

static int failures = 0;

static void check(bool ok, const std::string& what) {
	std::cout << (ok ? "  PASS " : "  FAIL ") << what << "\n";
	if (!ok) ++failures;
}

// ---------------------------------------------------------------------------
// Minimal Tripos mol2 builder (1-based atom ids, as in the format).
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
		return (int)sybyl.size();
	}
	void bond(int a, int b, const char* type) { ba.push_back(a); bb.push_back(b); bt.push_back(type); }

	std::string text() const {
		std::ostringstream s;
		s << "@<TRIPOS>MOLECULE\n" << name << "\n"
		  << sybyl.size() << " " << ba.size() << " 0 0 0\nSMALL\nNO_CHARGES\n@<TRIPOS>ATOM\n";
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
	// Rigidly moves every atom: rotate by `ang` about z, then translate.
	void transform(double ang, double tx, double ty, double tz) {
		for (size_t i = 0; i < x.size(); ++i) {
			const double nx = std::cos(ang) * x[i] - std::sin(ang) * y[i];
			const double ny = std::sin(ang) * x[i] + std::cos(ang) * y[i];
			x[i] = nx + tx; y[i] = ny + ty; z[i] += tz;
		}
	}
};

// A six-ring plus a terminal methyl on ring atom `sub`. `first` types ring atom 0,
// so a pyridine (an ASYMMETRIC scaffold, one unique match) is the same call.
static mol_builder ringed(const std::string& name, int sub, const char* first = "C.ar",
                          bool drop_one_ring_atom = false) {
	mol_builder m(name);
	std::vector<int> id;
	const int n = drop_one_ring_atom ? 5 : 6;   // dropping one atom opens the ring
	for (int i = 0; i < n; ++i) {
		const double a = i * (M_PI / 3.0);
		id.push_back(m.add(i == 0 ? first : "C.ar", 1.39 * std::cos(a), 1.39 * std::sin(a), 0.0));
	}
	for (int i = 0; i + 1 < n; ++i) m.bond(id[i], id[i + 1], "ar");
	if (!drop_one_ring_atom) m.bond(id[n - 1], id[0], "ar");
	if (sub >= 0 && sub < n) {
		const double a = sub * (M_PI / 3.0);
		const int c = m.add("C.3", 2.90 * std::cos(a), 2.90 * std::sin(a), 0.0);
		m.bond(id[sub], c, "1");
	}
	return m;
}

// The bare six-ring on its own, as a scaffold file.
static mol_builder bare_ring(const std::string& name, const char* first = "C.ar") {
	return ringed(name, -1, first);
}

static std::string WORK;

static std::string put(const std::string& stem, const mol_builder& m) {
	const std::string path = WORK + "/" + stem + ".mol2";
	std::ofstream f(path.c_str()); f << m.text(); f.close();
	return path;
}

static std::string slurp(const std::string& path) {
	std::ifstream f(path.c_str());
	std::ostringstream s; s << f.rdbuf();
	return s.str();
}

static bool exists(const std::string& path) {
	std::ifstream f(path.c_str());
	return f.good();
}

// How many coordinate lines does a `_ref.txt` carry? (This is the anchor count the
// engine will restrain.)
static int ref_points(const std::string& path) {
	std::ifstream f(path.c_str());
	std::string line; int n = 0;
	while (std::getline(f, line))
		if (!line.empty() && line[0] != '#') ++n;
	return n;
}

// The one sp3 carbon (the methyl) of a written molecule.
static vec methyl_of(const std::string& path, bool& found) {
	const mol2_molecule m = read_mol2(path);
	found = false;
	for (size_t i = 0; i < m.atoms.size(); ++i)
		if (m.atoms[i].sybyl == "C.3") { found = true; return m.atoms[i].coord; }
	return vec(0, 0, 0);
}

// Runs single-pair prep, capturing stdout so the gate's message can be asserted on.
static int run_pair(const prepare_tether_options& o, std::string* out = 0) {
	std::ostringstream sink;
	std::streambuf* old = std::cout.rdbuf(sink.rdbuf());
	const int rc = run_prepare_tether(o);
	std::cout.rdbuf(old);
	if (out) *out = sink.str();
	return rc;
}

static int run_batch(const prepare_tether_options& o, std::string* out = 0) {
	std::ostringstream sink;
	std::streambuf* old = std::cout.rdbuf(sink.rdbuf());
	const int rc = run_prepare_tether_batch(o);
	std::cout.rdbuf(old);
	if (out) *out = sink.str();
	return rc;
}

int main(int argc, char* argv[]) {
	std::cout << "prepare_tether_test -- prepare_tether.cpp (--prepare_tether)\n\n";

	if (argc > 1) {
		WORK = argv[1];
	} else {
		char tmpl[] = "/tmp/prepare_tether_test.XXXXXX";
		const char* d = mkdtemp(tmpl);
		if (!d) { std::cout << "  FAIL cannot create a work directory\n"; return 1; }
		WORK = d;
	}

	// -- 1. an asymmetric scaffold: the alignment is unique and exact -----------
	std::cout << "1. asymmetric (pyridine) scaffold: a rigid displacement is undone exactly\n";
	{
		mol_builder ref = ringed("ref", 3, "N.ar");
		mol_builder ana = ringed("ana", 3, "N.ar");
		ana.transform(0.7, 4.0, -3.0, 2.5);         // rotate 0.7 rad about z, then translate
		const std::string rf = put("p1_ref", ref), af = put("p1_ana", ana);
		const std::string sf = put("p1_scaffold", bare_ring("scaffold", "N.ar"));

		prepare_tether_options o;
		o.ref_file = rf; o.analog_file = af; o.scaffold_mol2 = sf;
		o.out_ligand = WORK + "/p1_out.mol2"; o.out_ref = WORK + "/p1_ref.txt";
		std::string log;
		check(run_pair(o, &log) == 0, "single-pair prep succeeds");
		check(exists(o.out_ligand) && exists(o.out_ref), "both outputs are written");
		check(ref_points(o.out_ref) == 6, "the reference file carries all 6 scaffold anchors");

		// Every atom of the aligned analog must land on its reference partner.
		const mol2_molecule a = read_mol2(o.out_ligand), r = read_mol2(rf);
		double worst = 0;
		if (a.atoms.size() == r.atoms.size())
			for (size_t i = 0; i < a.atoms.size(); ++i) {
				const double d = (a.atoms[i].coord - r.atoms[i].coord).norm();
				if (d > worst) worst = d;
			}
		else
			worst = 1e9;
		std::cout << "    worst per-atom displacement = " << worst << " A\n";
		check(worst < 1e-3, "the analog is superposed back onto the reference (< 0.001 A)");

		// The anchors are the REFERENCE's own scaffold coordinates.
		const mol2_molecule ring = read_mol2(sf);
		std::ifstream rp((o.out_ref).c_str());
		std::string line; std::vector<vec> pts;
		while (std::getline(rp, line)) {
			if (line.empty() || line[0] == '#') continue;
			std::istringstream ls(line); double px, py, pz; ls >> px >> py >> pz;
			pts.push_back(vec(px, py, pz));
		}
		bool all_on_ref = (pts.size() == 6);
		for (size_t i = 0; i < pts.size() && all_on_ref; ++i) {
			double best = 1e9;
			for (size_t j = 0; j < r.atoms.size(); ++j)
				best = std::min(best, (double)(pts[i] - r.atoms[j].coord).norm());
			if (best > 1e-2) all_on_ref = false;
		}
		check(all_on_ref, "every anchor sits on a reference atom (anchors come from the reference)");
	}

	// -- 2. row 20: the symmetry gate ------------------------------------------
	std::cout << "\n2. symmetric (benzene) scaffold: the gate breaks the tie on context\n";
	{
		// Reference and analog are the same molecule, the analog turned by exactly one
		// ring step (60 deg) and moved away. Over a BARE benzene ring all twelve ring
		// automorphisms superpose at ~0 RMSD, so scaffold RMSD alone cannot choose --
		// and eleven of the twelve choices throw the methyl 2.4-4.8 A off its partner.
		mol_builder ref = ringed("ref", 0);
		mol_builder ana = ringed("ana", 0);
		ana.transform(M_PI / 3.0, 6.0, 1.0, 0.0);
		const std::string rf = put("p2_ref", ref), af = put("p2_ana", ana);
		const std::string sf = put("p2_scaffold", bare_ring("scaffold"));

		prepare_tether_options o;
		o.ref_file = rf; o.analog_file = af; o.scaffold_mol2 = sf;
		o.out_ligand = WORK + "/p2_out.mol2"; o.out_ref = WORK + "/p2_ref.txt";
		std::string log;
		check(run_pair(o, &log) == 0, "single-pair prep succeeds on a symmetric core");
		check(log.find("symmetry gate") != std::string::npos,
		      "the symmetry gate reports itself (it is not silent)");
		// Without this, the test could pass on a case the old rule got right by luck.
		// The NOTE line is printed only when the gate CHANGED the old rule's pick, so
		// its presence proves the scenario is adversarial: delete the gate and the
		// substituent check below fails.
		check(log.find("RMSD alone would have picked") != std::string::npos,
		      "the scenario is adversarial: scaffold RMSD alone picks a DIFFERENT match");

		bool got_a = false, got_r = false;
		const vec ma = methyl_of(o.out_ligand, got_a);
		const vec mr = methyl_of(rf, got_r);
		const double d = (got_a && got_r) ? (double)(ma - mr).norm() : 1e9;
		std::cout << "    methyl displacement after alignment = " << d << " A\n";
		check(d < 0.5,
		      "the substituent stays on its reference partner -- the RMSD-only choice "
		      "would have rotated it around the ring (row 20's defect)");
	}

	// -- 3. row 24: batch mode anchors a PER-LIGAND partial match ---------------
	std::cout << "\n3. batch mode: a ligand missing one scaffold atom anchors a partial match\n";
	{
		mol_builder ref = ringed("ref", 0);
		mol_builder whole = ringed("whole", 0);
		mol_builder broken = ringed("broken", 0, "C.ar", /*drop_one_ring_atom=*/true);
		whole.transform(0.3, 2.0, 1.0, 0.0);
		broken.transform(-0.4, -2.0, 2.0, 0.0);

		const std::string rf = put("p3_ref", ref);
		const std::string sf = put("p3_scaffold", bare_ring("scaffold"));
		const std::string db = WORK + "/p3_analogs.mol2";
		{ std::ofstream f(db.c_str()); f << whole.text() << broken.text(); }

		prepare_tether_options o;
		o.batch = true; o.ref_file = rf; o.analogs_file = db; o.scaffold_mol2 = sf;
		o.out_dir = WORK + "/p3_out"; o.min_scaffold_frac = 0.7;
		std::string log;
		check(run_batch(o, &log) == 0, "batch prep succeeds");
		const int n_whole  = ref_points(o.out_dir + "/whole_ref.txt");
		const int n_broken = ref_points(o.out_dir + "/broken_ref.txt");
		std::cout << "    anchors: whole = " << n_whole << ", broken = " << n_broken << "\n";
		check(n_whole == 6, "the complete analog anchors all 6 scaffold atoms");
		check(n_broken > 0 && n_broken < 6,
		      "the incomplete analog anchors FEWER atoms -- the anchor count is "
		      "per-ligand, so the shipped core is a template and not the anchor set (row 24)");

		// Below min_scaffold_frac the same analog must be refused, not silently
		// anchored on whatever matched.
		prepare_tether_options strict = o;
		strict.out_dir = WORK + "/p3_out_strict";
		strict.min_scaffold_frac = 1.0;
		run_batch(strict, 0);
		check(exists(strict.out_dir + "/whole_ref.txt"), "at frac = 1.0 the complete analog still passes");
		check(!exists(strict.out_dir + "/broken_ref.txt"),
		      "at frac = 1.0 the incomplete analog is refused rather than partly anchored");
	}

	// -- 4. the written files must not depend on the diagnostic thresholds ------
	std::cout << "\n4. `--tether_resolve_tol` / `--tether_ambiguity_tol` change the diagnostic only\n";
	{
		mol_builder ref = ringed("ref", 3, "N.ar");
		mol_builder ana = ringed("ana", 3, "N.ar");
		ana.transform(1.1, -3.0, 2.0, -1.0);
		const std::string rf = put("p4_ref", ref);
		const std::string sf = put("p4_scaffold", bare_ring("scaffold", "N.ar"));
		const std::string db = WORK + "/p4_analogs.mol2";
		{ std::ofstream f(db.c_str()); f << ana.text(); }

		prepare_tether_options lo;
		lo.batch = true; lo.ref_file = rf; lo.analogs_file = db; lo.scaffold_mol2 = sf;
		lo.out_dir = WORK + "/p4_lo"; lo.resolve_tol = 0.3; lo.ambiguity_tol = 0.5;
		prepare_tether_options hi = lo;
		hi.out_dir = WORK + "/p4_hi"; hi.resolve_tol = 0.9; hi.ambiguity_tol = 1.5;

		check(run_batch(lo, 0) == 0 && run_batch(hi, 0) == 0, "both tolerance settings run");
		const bool same_ref = slurp(lo.out_dir + "/ana_ref.txt") == slurp(hi.out_dir + "/ana_ref.txt");
		const bool same_lig = slurp(lo.out_dir + "/ana.mol2")    == slurp(hi.out_dir + "/ana.mol2");
		check(same_ref, "the `_ref.txt` anchors are byte-identical across tolerances");
		check(same_lig, "the aligned ligand is byte-identical across tolerances "
		                "(what benchmark/sweep.sh's shared prep directory depends on)");
	}

	// -- 5. refusals are refusals: no half-written outputs ---------------------
	std::cout << "\n5. bad inputs fail loudly and write nothing\n";
	{
		mol_builder ref = ringed("ref", 0);
		const std::string rf = put("p5_ref", ref);
		const std::string sf = put("p5_scaffold", bare_ring("scaffold"));

		prepare_tether_options missing;
		missing.ref_file = rf; missing.analog_file = WORK + "/does_not_exist.mol2";
		missing.scaffold_mol2 = sf;
		missing.out_ligand = WORK + "/p5a_out.mol2"; missing.out_ref = WORK + "/p5a_ref.txt";
		std::ostringstream err_sink;
		std::streambuf* olde = std::cerr.rdbuf(err_sink.rdbuf());
		const int rc_missing = run_pair(missing, 0);
		std::cerr.rdbuf(olde);
		check(rc_missing != 0, "a missing analog file returns non-zero");
		check(!exists(missing.out_ligand) && !exists(missing.out_ref),
		      "and writes neither output");

		// A scaffold that cannot match (a ring the analog does not contain).
		mol_builder ana = ringed("ana", 0);
		const std::string af = put("p5_ana", ana);
		prepare_tether_options nomatch;
		nomatch.ref_file = rf; nomatch.analog_file = af;
		nomatch.scaffold_mol2 = put("p5_big_scaffold", bare_ring("scaffold", "N.ar"));
		nomatch.out_ligand = WORK + "/p5b_out.mol2"; nomatch.out_ref = WORK + "/p5b_ref.txt";
		olde = std::cerr.rdbuf(err_sink.rdbuf());
		const int rc_nomatch = run_pair(nomatch, 0);
		std::cerr.rdbuf(olde);
		check(rc_nomatch != 0, "a scaffold absent from the ligand returns non-zero");
		check(!exists(nomatch.out_ligand) && !exists(nomatch.out_ref), "and writes neither output");
	}

	std::cout << "\n" << (failures == 0 ? "OVERALL: PASS" : "OVERALL: FAIL") << "\n";
	return failures == 0 ? 0 : 1;
}
