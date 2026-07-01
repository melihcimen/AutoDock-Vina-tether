#include <iostream>
#include <iomanip>
#include "tether.h"

fl tether_energy_only(const std::vector<tether_restraint>& tethers, const vecv& coords) {
	fl total = 0;
	VINA_FOR_IN(i, tethers) {
		const tether_restraint& t = tethers[i];
		vec u = coords[t.atom] - t.ref;
		fl d = u.norm();
		if (d > t.tol) {
			fl ex = d - t.tol;
			total += t.k * ex * ex;
		}
	}
	return total;
}

bool run_scenario(const char* name, vec atom_coord, vec ref, fl k, fl tol) {
	std::cout << "=== Scenario: " << name << " ===\n";

	std::vector<tether_restraint> tethers(1);
	tethers[0].atom = 0;
	tethers[0].ref = ref;
	tethers[0].k = k;
	tethers[0].tol = tol;

	vecv coords(1);
	coords[0] = atom_coord;

	vecv minus_forces(1);
	minus_forces[0] = vec(0, 0, 0);

	fl e = eval_tether_deriv(tethers, coords, minus_forces);
	std::cout << "energy = " << e << "\n";

	const fl h = 1e-5;
	bool ok = true;
	for (sz dim = 0; dim < 3; ++dim) {
		vecv plus = coords;
		vecv minus = coords;
		plus[0][dim] += h;
		minus[0][dim] -= h;

		fl e_plus = tether_energy_only(tethers, plus);
		fl e_minus = tether_energy_only(tethers, minus);
		fl numerical = (e_plus - e_minus) / (2 * h);
		fl analytic = minus_forces[0][dim];

		fl diff = std::fabs(analytic - numerical);
		std::cout << "  dim " << dim
		           << ": analytic = " << std::setprecision(10) << analytic
		           << ", numerical = " << std::setprecision(10) << numerical
		           << ", diff = " << diff << "\n";

		if (diff > 1e-4) ok = false;
	}

	std::cout << (ok ? "PASS" : "FAIL") << "\n\n";
	return ok;
}

int main() {
	bool ok1 = run_scenario("outside tolerance", vec(5.0, 3.0, 1.0), vec(2.0, 2.0, 2.0), 10.0, 1.0);
	bool ok2 = run_scenario("inside tolerance (expect zero gradient)", vec(2.2, 2.0, 2.0), vec(2.0, 2.0, 2.0), 10.0, 1.0);

	bool all_ok = ok1 && ok2;
	std::cout << "OVERALL: " << (all_ok ? "PASS" : "FAIL") << "\n";
	return all_ok ? 0 : 1;
}
