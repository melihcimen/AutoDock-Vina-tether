// Standalone unit test for kabsch.cpp. Build:
//   g++ -std=c++11 -I src/lib src/lib/kabsch_test.cpp src/lib/kabsch.cpp -o kabsch_test
#include <iostream>
#include <iomanip>
#include <cmath>
#include <vector>
#include "kabsch.h"

static int failures = 0;
static void check(bool ok, const std::string& msg) {
	std::cout << (ok ? "  PASS " : "  FAIL ") << msg << "\n";
	if (!ok) ++failures;
}

// Rotation R = Rz(a) * Ry(b) * Rx(c), built independently of kabsch's internal
// quaternion->matrix formula (so a sign bug there cannot hide).
static vec apply_known(fl a, fl b, fl c, const vec& v) {
	// Rx(c)
	vec r1(v[0], std::cos(c) * v[1] - std::sin(c) * v[2], std::sin(c) * v[1] + std::cos(c) * v[2]);
	// Ry(b)
	vec r2(std::cos(b) * r1[0] + std::sin(b) * r1[2], r1[1], -std::sin(b) * r1[0] + std::cos(b) * r1[2]);
	// Rz(a)
	vec r3(std::cos(a) * r2[0] - std::sin(a) * r2[1], std::sin(a) * r2[0] + std::cos(a) * r2[1], r2[2]);
	return r3;
}

static fl det3(const mat& m) {
	return m(0,0) * (m(1,1)*m(2,2) - m(1,2)*m(2,1))
	     - m(0,1) * (m(1,0)*m(2,2) - m(1,2)*m(2,0))
	     + m(0,2) * (m(1,0)*m(2,1) - m(1,1)*m(2,0));
}

int main() {
	std::cout << std::fixed << std::setprecision(8);

	// A non-coplanar reference cloud.
	std::vector<vec> src;
	src.push_back(vec(1.0, 0.0, 0.0));
	src.push_back(vec(0.0, 2.0, 0.0));
	src.push_back(vec(0.0, 0.0, 3.0));
	src.push_back(vec(1.5, -1.0, 0.5));
	src.push_back(vec(-2.0, 1.0, -1.0));

	// --- Test 1: identical sets -> identity rotation, zero RMSD ---
	{
		rigid_transform tf = kabsch_superpose(src, src);
		std::vector<vec> out;
		for (sz i = 0; i < src.size(); ++i) out.push_back(tf.apply(src[i]));
		check(point_set_rmsd(out, src) < 1e-9, "identity: RMSD ~ 0");
		check(std::fabs(det3(tf.R) - 1.0) < 1e-9, "identity: det(R) = +1");
	}

	// --- Test 2: recover a known rigid rotation + translation ---
	{
		fl a = 0.30, b = -0.70, c = 1.10;
		vec tr(4.0, -2.5, 1.0);
		std::vector<vec> tgt;
		for (sz i = 0; i < src.size(); ++i) tgt.push_back(apply_known(a, b, c, src[i]) + tr);

		rigid_transform tf = kabsch_superpose(src, tgt);
		std::vector<vec> out;
		for (sz i = 0; i < src.size(); ++i) out.push_back(tf.apply(src[i]));
		fl rmsd = point_set_rmsd(out, tgt);
		std::cout << "    known-rotation fit RMSD = " << rmsd << "\n";
		check(rmsd < 1e-6, "known rotation: source maps onto target (RMSD ~ 0)");
		check(std::fabs(det3(tf.R) - 1.0) < 1e-6, "known rotation: proper rotation det(R) = +1");
	}

	// --- Test 3: reflection cannot be fit by a proper rotation ---
	{
		std::vector<vec> tgt;             // mirror through the z = 0 plane (det = -1)
		for (sz i = 0; i < src.size(); ++i) tgt.push_back(vec(src[i][0], src[i][1], -src[i][2]));

		rigid_transform tf = kabsch_superpose(src, tgt);
		std::vector<vec> out;
		for (sz i = 0; i < src.size(); ++i) out.push_back(tf.apply(src[i]));
		fl rmsd = point_set_rmsd(out, tgt);
		std::cout << "    reflection residual RMSD = " << rmsd << "\n";
		check(std::fabs(det3(tf.R) - 1.0) < 1e-6, "reflection: still returns proper rotation det(R) = +1");
		check(rmsd > 0.1, "reflection: cannot be fit (residual RMSD > 0.1)");
	}

	// --- Test 4: three-atom scaffold, identical rigid core -> every atom < 0.3 A ---
	{
		std::vector<vec> core;
		core.push_back(vec(14.789, 52.612, 15.983));
		core.push_back(vec(17.148, 55.406, 10.154));
		core.push_back(vec(16.747, 48.568, 17.608));
		fl a = -0.9, b = 0.4, c = 2.2;
		vec tr(-10.0, 3.0, 7.0);
		std::vector<vec> moved;
		for (sz i = 0; i < core.size(); ++i) moved.push_back(apply_known(a, b, c, core[i]) + tr);

		// Fit moved (source) back onto core (target).
		rigid_transform tf = kabsch_superpose(moved, core);
		fl worst = 0;
		for (sz i = 0; i < core.size(); ++i) {
			fl d = (tf.apply(moved[i]) - core[i]).norm();
			if (d > worst) worst = d;
		}
		std::cout << "    worst per-atom displacement = " << worst << "\n";
		check(worst < 0.3, "rigid core: every atom lands within 0.3 A of its partner");
	}

	std::cout << "\n" << (failures == 0 ? "OVERALL: PASS" : "OVERALL: FAIL") << "\n";
	return failures == 0 ? 0 : 1;
}
