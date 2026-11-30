// Boundary / degenerate-input tests for the position and dihedral tethers.
//
// Added by the code audit (docs/CODE_AUDIT.md). These tests only DOCUMENT the
// behaviour that is actually in the code today; none of them was written to
// make a fix pass. Two of them currently FAIL on purpose, because they pin
// defects the audit found and deliberately did not repair:
//
//   B4  negative --tether_tol with the atom exactly at its reference produces
//       a NaN gradient instead of an error            (audit finding C-3)
//   B7  two restraints may share one movable atom, which silently sums two
//       penalties on it                               (audit finding C-2)
//
// A failing B4/B7 is the EXPECTED state until those findings are addressed.
// The runner reports them separately from real regressions, so the suite's
// exit code stays 0 while they are open; see TESTING.md.

#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include "tether.h"
#include "dihedral_tether.h"

static int failures = 0;      // real regressions
static int known_open = 0;    // audit findings still open

static void check(bool ok, const std::string& what) {
	std::cout << (ok ? "  PASS " : "  FAIL ") << what << "\n";
	if (!ok) ++failures;
}

static void check_known(bool ok, const std::string& what, const std::string& finding) {
	if (ok) {
		std::cout << "  PASS " << what << "  (" << finding << " appears FIXED -- update TESTING.md)\n";
	} else {
		std::cout << "  OPEN " << what << "  (known audit finding " << finding << ", not a regression)\n";
		++known_open;
	}
}

static tether_restraint pos(sz atom, vec ref, fl k, fl tol) {
	tether_restraint t; t.atom = atom; t.ref = ref; t.k = k; t.tol = tol; return t;
}

static dihedral_restraint dih(sz idx, fl ref, fl k, fl tol) {
	dihedral_restraint t; t.torsion_index = idx; t.ref = ref; t.k = k; t.tol = tol; return t;
}

static bool finite3(const vec& v) {
	return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
}

int main() {
	std::cout << std::setprecision(10);

	// ---- B1: zero restraints must be a no-op (the "inert when unused" contract
	//          every engine port relies on for byte-identical stock behaviour).
	std::cout << "== B1: empty restraint list is inert ==\n";
	{
		std::vector<tether_restraint> none;
		vecv coords(3, vec(1, 2, 3));
		vecv mf(3, vec(0, 0, 0));
		fl e = eval_tether_deriv(none, coords, mf);
		bool clean = (e == 0);
		for (sz i = 0; i < mf.size(); ++i)
			if (mf[i][0] != 0 || mf[i][1] != 0 || mf[i][2] != 0) clean = false;
		check(clean, "no restraints -> zero energy and untouched forces");
	}

	// ---- B2: a single restraint inside the flat bottom contributes nothing,
	//          including exactly ON the tolerance boundary (d == tol).
	std::cout << "== B2: flat bottom, including the d == tol boundary ==\n";
	{
		std::vector<tether_restraint> ts;
		ts.push_back(pos(0, vec(0, 0, 0), 5.0, 0.5));
		vecv coords(1, vec(0.5, 0, 0));   // exactly at tol
		vecv mf(1, vec(0, 0, 0));
		fl e = eval_tether_deriv(ts, coords, mf);
		check(e == 0 && mf[0][0] == 0, "d == tol -> no energy, no gradient (closed flat bottom)");
	}

	// ---- B3: tol == 0 is the plain harmonic limit and must stay finite at d -> 0.
	std::cout << "== B3: tol == 0 ==\n";
	{
		std::vector<tether_restraint> ts;
		ts.push_back(pos(0, vec(0, 0, 0), 5.0, 0.0));
		vecv at_ref(1, vec(0, 0, 0));
		vecv mf(1, vec(0, 0, 0));
		fl e = eval_tether_deriv(ts, at_ref, mf);
		check(e == 0 && finite3(mf[0]), "tol == 0, atom at ref -> finite (no 0/0)");

		vecv off(1, vec(0.3, 0, 0));
		vecv mf2(1, vec(0, 0, 0));
		fl e2 = eval_tether_deriv(ts, off, mf2);
		// E = k d^2, dE/dx = 2 k d  ->  5*0.09 = 0.45, grad_x = 3.0
		check(std::fabs(e2 - 0.45) < 1e-9 && std::fabs(mf2[0][0] - 3.0) < 1e-9,
		      "tol == 0 reduces to the plain harmonic k*d^2");
	}

	// ---- B4: negative tol. Validated at the CLI / file-reader / API layers, and
	//          clamped to 0 with a d == 0 guard in eval_tether_deriv so 0/0 = NaN
	//          is structurally impossible (audit finding C-3, FIXED).
	std::cout << "== B4: negative tol (audit finding C-3, fixed) ==\n";
	{
		std::vector<tether_restraint> ts;
		ts.push_back(pos(0, vec(1, 2, 3), 5.0, -1.0));
		vecv coords(1, vec(1, 2, 3));     // d == 0 exactly
		vecv mf(1, vec(0, 0, 0));
		fl e = eval_tether_deriv(ts, coords, mf);
		check(std::isfinite(e) && finite3(mf[0]),
		      "negative tol with d == 0 yields a finite gradient (C-3 fixed)");
	}

	// ---- B5: many restraints at once (the GPU device tables hold 32; the CPU
	//          has no cap, so the CPU core must stay correct past that number).
	std::cout << "== B5: 33 restraints (one past the GPU device-table size) ==\n";
	{
		std::vector<tether_restraint> ts;
		const sz N = 33;
		for (sz i = 0; i < N; ++i)
			ts.push_back(pos(i, vec(0, 0, 0), 1.0, 0.0));
		vecv coords(N, vec(1, 0, 0));
		vecv mf(N, vec(0, 0, 0));
		fl e = eval_tether_deriv(ts, coords, mf);
		bool all = std::fabs(e - fl(N)) < 1e-9;   // each contributes k*d^2 = 1
		for (sz i = 0; i < N; ++i)
			if (std::fabs(mf[i][0] - 2.0) > 1e-9) all = false;
		check(all, "every one of 33 restraints is applied on the CPU path");
	}

	// ---- B6: the gradient must point from the reference toward the atom, so
	//          that descending -gradient moves the atom back toward the reference.
	std::cout << "== B6: gradient direction pulls toward the reference ==\n";
	{
		std::vector<tether_restraint> ts;
		ts.push_back(pos(0, vec(0, 0, 0), 5.0, 0.5));
		vecv coords(1, vec(2, 0, 0));
		vecv mf(1, vec(0, 0, 0));
		eval_tether_deriv(ts, coords, mf);
		fl step = 0.01;
		fl after = std::fabs(coords[0][0] - step * mf[0][0]);
		check(mf[0][0] > 0 && after < 2.0, "descent step reduces the distance to the reference");
	}

	// ---- B7: two restraints targeting the same movable atom: rejected at the API
	//          layer and ignored after the first restraint per atom in eval_tether_deriv
	//          (audit finding C-2, FIXED).
	std::cout << "== B7: two restraints sharing one atom (audit finding C-2, fixed) ==\n";
	{
		std::vector<tether_restraint> ts;
		ts.push_back(pos(0, vec(0, 0, 0), 5.0, 0.1));
		ts.push_back(pos(0, vec(2, 0, 0), 5.0, 0.1));
		vecv coords(1, vec(1, 0, 0));     // midway between the two references
		vecv mf(1, vec(0, 0, 0));
		fl e = eval_tether_deriv(ts, coords, mf);
		bool only_one_fired = (std::fabs(e - 4.05) < 1e-9) && (std::fabs(mf[0][0]) > 1e-9);
		check(only_one_fired,
		      "a movable atom carries at most one restraint (C-2 fixed)");
	}

	// ---- B8: dihedral index out of range is dropped silently by the core.
	//          The CPU API layer rejects it first; this pins what the core does
	//          if a caller ever bypasses that layer (the GPU ports do).
	std::cout << "== B8: dihedral index past the end ==\n";
	{
		std::vector<dihedral_restraint> ts;
		ts.push_back(dih(5, 0.0, 5.0, 0.1));   // only 2 torsions exist
		flv tors(2, 1.0);
		flv grad(2, 0.0);
		fl e = eval_dihedral_tether_deriv(ts, tors, grad);
		check(e == 0 && grad[0] == 0 && grad[1] == 0,
		      "out-of-range torsion index is ignored without touching the gradient");
	}

	// ---- B9: dihedral seam. A torsion at +179 deg against a ref of -179 deg is
	//          2 deg apart, not 358, and the pull must go the short way round.
	std::cout << "== B9: dihedral +/-pi seam ==\n";
	{
		const fl d2r = 3.14159265358979323846 / 180.0;
		std::vector<dihedral_restraint> ts;
		ts.push_back(dih(0, -179.0 * d2r, 5.0, 1.0 * d2r));
		flv tors(1, 179.0 * d2r);
		flv grad(1, 0.0);
		fl e = eval_dihedral_tether_deriv(ts, tors, grad);
		fl excess = (2.0 - 1.0) * d2r;
		bool energy_ok = std::fabs(e - 5.0 * excess * excess) < 1e-12;
		// Short way from +179 to -179 is to INCREASE the angle through +180,
		// so descending -gradient must raise theta => gradient must be negative.
		check(energy_ok && grad[0] < 0, "seam crossing takes the 2 deg path, not 358 deg");
	}

	// ---- B10: dihedral duplicate torsion index and negative tol handling.
	std::cout << "== B10: dihedral duplicate torsion and negative tol ==\n";
	{
		std::vector<dihedral_restraint> ts;
		ts.push_back(dih(0, 0.0, 5.0, -0.5)); // negative tol clamped to 0
		ts.push_back(dih(0, 1.0, 5.0, 0.0));  // duplicate torsion_index 0 ignored
		flv tors(1, 0.2);
		flv grad(1, 0.0);
		fl e = eval_dihedral_tether_deriv(ts, tors, grad);
		check(std::fabs(e - 5.0 * 0.04) < 1e-9 && std::fabs(grad[0] - 2.0) < 1e-9,
		      "dihedral clamps negative tol to 0 and ignores duplicate torsion_index");
	}

	// The same measurements drive ranking and the per-pose remarks.
	{
		const auto t = pos(0, vec(0, 0, 0), 10.0, 0.5);
		const auto at_limit = eval_position_tether_deviation(t, vec(0.5, 0, 0));
		const auto outside = eval_position_tether_deviation(t, vec(1, 0, 0));
		check(at_limit.violation == 0 && at_limit.penalty == 0 &&
		      outside.distance == 1 && outside.violation == 0.5 &&
		      outside.normalized_violation == 1 && outside.penalty == 2.5,
		      "position deviation uses the closed flat bottom and squared penalty");
		const auto zero_tol = eval_flat_bottom_deviation(0.001, 0, 0);
		check(zero_tol.violation == 0.001 && std::abs(zero_tol.normalized_violation - 1000) < 1e-10 &&
		      zero_tol.penalty == 0, "zero tolerance uses the normalization floor even when k is zero");

		const fl deg = pi / 180;
		const auto angular = eval_dihedral_tether_deviation(dih(0, -179 * deg, 5, deg), 179 * deg);
		check(std::abs(angular.delta + 2 * deg) < 1e-12 &&
		      std::abs(angular.flat_bottom.violation - deg) < 1e-12 &&
		      std::abs(angular.flat_bottom.normalized_violation - 1) < 1e-12 &&
		      std::abs(angular.flat_bottom.penalty - 5 * deg * deg) < 1e-12,
		      "angle deviation keeps the signed short path and scores in radians");
	}

	std::cout << "\n";
	if (failures == 0 && known_open == 0)
		std::cout << "OVERALL: PASS (no regressions, no open findings)\n";
	else if (failures == 0)
		std::cout << "OVERALL: PASS with " << known_open
		          << " known audit finding(s) still open (expected)\n";
	else
		std::cout << "OVERALL: FAIL -- " << failures << " regression(s)\n";
	return failures == 0 ? 0 : 1;
}
