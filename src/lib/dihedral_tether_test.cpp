#include <iostream>
#include <iomanip>
#include <cmath>
#include "dihedral_tether.h"

// Energy-only recompute, mirroring the analytic energy in
// eval_dihedral_tether_deriv, for finite-difference checking.
fl dihedral_energy_only(const std::vector<dihedral_restraint>& tethers, const flv& torsions) {
	fl total = 0;
	VINA_FOR_IN(i, tethers) {
		const dihedral_restraint& t = tethers[i];
		if (t.torsion_index >= torsions.size()) continue;
		fl delta = normalized_angle(torsions[t.torsion_index] - t.ref);
		fl ad = std::abs(delta);
		if (ad > t.tol) {
			fl ex = ad - t.tol;
			total += t.k * ex * ex;
		}
	}
	return total;
}

// A "real torsion" scenario: theta is an actual ligand torsion value (radians,
// deviation from input pose), ref/tol as they'd be after deg->rad conversion.
// active = whether the penalty is expected to engage (theta outside tol).
bool run_scenario(const char* name, fl theta, fl ref, fl k, fl tol, bool active) {
	std::cout << "=== Scenario: " << name << " ===\n";
	std::cout << "  theta=" << theta << " ref=" << ref << " k=" << k << " tol=" << tol << " rad\n";

	std::vector<dihedral_restraint> tethers(1);
	tethers[0].torsion_index = 0;
	tethers[0].ref = ref;
	tethers[0].k = k;
	tethers[0].tol = tol;

	flv torsions(1, theta);
	flv grad(1, 0.0);

	fl e = eval_dihedral_tether_deriv(tethers, torsions, grad);
	std::cout << "  energy = " << e << "\n";

	const fl h = 1e-6;
	flv plus(1, theta + h), minus(1, theta - h);
	fl e_plus = dihedral_energy_only(tethers, plus);
	fl e_minus = dihedral_energy_only(tethers, minus);
	fl numerical = (e_plus - e_minus) / (2 * h);
	fl analytic = grad[0];
	fl diff = std::fabs(analytic - numerical);

	std::cout << "  analytic dE/dtheta = " << std::setprecision(10) << analytic
	          << ", numerical = " << numerical << ", diff = " << diff << "\n";

	bool grad_ok = (diff < 1e-4);

	// Expected sign is derived from the WRAPPED deviation (the actual quantity
	// the penalty acts on) -- not hand-annotated, so seam cases are self-checking.
	fl signed_dev = normalized_angle(theta - ref);
	int expect_sign = (std::fabs(signed_dev) > tol) ? ((signed_dev > 0) ? 1 : -1) : 0;

	bool sign_ok = true;
	if (!active) {
		// Inside tol: expect exactly zero energy and gradient.
		sign_ok = (e == 0.0 && analytic == 0.0);
		std::cout << "  inside tol: energy&grad zero? " << (sign_ok ? "yes" : "NO") << "\n";
	} else {
		int grad_sign = (analytic > 0) ? 1 : ((analytic < 0) ? -1 : 0);
		// BFGS descends -gradient; a descent step must reduce |wrapped deviation|.
		fl step = 1e-3;
		fl theta_next = theta - step * analytic;
		fl dev_before = std::fabs(signed_dev);
		fl dev_after = std::fabs(normalized_angle(theta_next - ref));
		bool pulls = (dev_after < dev_before);
		std::cout << "  wrapped dev=" << signed_dev << " grad_sign=" << grad_sign
		          << " expected(from dev)=" << expect_sign
		          << "; descent step: |dev| " << dev_before << " -> " << dev_after
		          << (pulls ? "  (PULLS toward ref)" : "  (PUSHES away!)") << "\n";
		sign_ok = (grad_sign == expect_sign) && pulls;
	}

	bool ok = grad_ok && sign_ok;
	std::cout << (ok ? "PASS" : "FAIL") << "\n\n";
	return ok;
}

int main() {
	const fl deg = pi / 180.0;
	bool ok = true;

	// Positive deviation, outside tol: theta=40deg, ref=0, tol=10deg.
	ok &= run_scenario("positive deviation outside tol (ref=0)", 40 * deg, 0.0, 5.0, 10 * deg, true);
	// Negative deviation, outside tol: theta=-50deg, ref=0.
	ok &= run_scenario("negative deviation outside tol (ref=0)", -50 * deg, 0.0, 5.0, 10 * deg, true);
	// Inside tol: theta=5deg, ref=0, tol=10deg. Expect zero energy and zero gradient.
	ok &= run_scenario("inside tol (expect zero grad)", 5 * deg, 0.0, 5.0, 10 * deg, false);
	// Non-zero reference: theta=100deg, ref=60deg, tol=10deg. Deviation +40deg.
	ok &= run_scenario("nonzero ref, positive deviation", 100 * deg, 60 * deg, 8.0, 10 * deg, true);
	// SEAM / wraparound: theta=+170deg, ref=-170deg. Wrapped deviation is -20deg (not +340).
	// Tests that normalized_angle takes the short way round the +/-180 seam.
	ok &= run_scenario("wraparound seam (+170 vs -170)", 170 * deg, -170 * deg, 5.0, 10 * deg, true);
	// SEAM other direction: theta=-175deg, ref=+175deg. Wrapped deviation +10deg; tol 5deg.
	ok &= run_scenario("wraparound seam (-175 vs +175)", -175 * deg, 175 * deg, 5.0, 5 * deg, true);

	std::cout << "OVERALL: " << (ok ? "PASS" : "FAIL") << "\n";
	return ok ? 0 : 1;
}
