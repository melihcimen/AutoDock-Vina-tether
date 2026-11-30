// Standalone round-trip test for mol2.cpp. Build:
//   g++ -std=c++11 -I src/lib src/lib/mol2_test.cpp src/lib/mol2.cpp \
//       -lboost_filesystem -lboost_system -o mol2_test
// Usage: mol2_test <input.mol2> <tmp_out.mol2>
#include <iostream>
#include <fstream>
#include <cmath>
#include "mol2.h"

static long r3(fl x) { return (long)std::floor(x * 1000.0 + 0.5); } // round to 3 decimals

int main(int argc, char** argv) {
	if (argc < 3) {
		std::cerr << "usage: mol2_test <input.mol2> <tmp_out.mol2>\n";
		return 2;
	}
	int failures = 0;

	mol2_molecule a = read_mol2(argv[1]);
	write_mol2(a, argv[2]);
	mol2_molecule b = read_mol2(argv[2]);

	std::cout << "read " << a.atoms.size() << " atoms, " << a.bonds.size() << " bonds\n";

	if (a.atoms.size() != b.atoms.size()) { std::cout << "  FAIL atom count differs\n"; ++failures; }
	if (a.bonds.size() != b.bonds.size()) { std::cout << "  FAIL bond count differs\n"; ++failures; }

	int coord_mismatch = 0;
	for (sz i = 0; i < a.atoms.size() && i < b.atoms.size(); ++i) {
		for (int d = 0; d < 3; ++d)
			if (r3(a.atoms[i].coord[d]) != r3(b.atoms[i].coord[d])) ++coord_mismatch;
		if (a.atoms[i].element != b.atoms[i].element) { std::cout << "  FAIL element differs at atom " << i << "\n"; ++failures; }
		if (a.atoms[i].sybyl != b.atoms[i].sybyl) { std::cout << "  FAIL sybyl differs at atom " << i << "\n"; ++failures; }
	}
	if (coord_mismatch) { std::cout << "  FAIL " << coord_mismatch << " coordinate(s) differ at 3 decimals\n"; ++failures; }
	else std::cout << "  PASS all coordinates preserved to 3 decimals\n";

	int bond_mismatch = 0;
	for (sz i = 0; i < a.bonds.size() && i < b.bonds.size(); ++i)
		if (a.bonds[i].a != b.bonds[i].a || a.bonds[i].b != b.bonds[i].b ||
		    a.bonds[i].type != b.bonds[i].type) ++bond_mismatch;
	if (bond_mismatch) { std::cout << "  FAIL " << bond_mismatch << " bond(s) differ\n"; ++failures; }
	else std::cout << "  PASS all bonds preserved\n";

	// Multi-molecule mol2 test: read_mol2 must return only the first block,
	// while read_multi_mol2 returns both blocks.
	{
		std::ofstream multi(argv[2]);
		for (sz i = 0; i < a.raw_lines.size(); ++i) multi << a.raw_lines[i] << "\n";
		for (sz i = 0; i < a.raw_lines.size(); ++i) multi << a.raw_lines[i] << "\n";
		multi.close();

		mol2_molecule first_only = read_mol2(argv[2]);
		std::vector<mol2_molecule> both = read_multi_mol2(argv[2]);
		if (first_only.atoms.size() != a.atoms.size() || first_only.bonds.size() != a.bonds.size() || both.size() != 2) {
			std::cout << "  FAIL multi-block read_mol2 returned " << first_only.atoms.size()
			          << " atoms (expected " << a.atoms.size() << "), multi=" << both.size() << "\n";
			++failures;
		} else {
			std::cout << "  PASS read_mol2 extracts only the first block on multi-mol2 input\n";
		}
	}

	std::cout << (failures == 0 ? "OVERALL: PASS\n" : "OVERALL: FAIL\n");
	return failures == 0 ? 0 : 1;
}
