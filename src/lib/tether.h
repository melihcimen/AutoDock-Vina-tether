#ifndef VINA_TETHER_H
#define VINA_TETHER_H

#include "common.h"

struct tether_restraint {
	sz atom;      // index into the model's movable coords array (0-based)
	vec ref;      // reference coordinate (x, y, z)
	fl k;         // force constant (kcal/mol/Angstrom^2)
	fl tol;       // tolerance radius in Angstrom; no penalty within this distance
};

struct tether_deviation {
	fl distance;
	fl violation;
	fl normalized_violation;
	fl penalty;
};

// distance and tolerance must use the same units. The caller supplies a
// non-negative distance (an absolute angular difference for a dihedral).
inline tether_deviation eval_flat_bottom_deviation(fl distance, fl tol, fl k) {
	const fl violation = std::max<fl>(0, distance - tol);
	return {distance, violation, violation / std::max<fl>(tol, 1e-6),
	        k * violation * violation};
}

inline tether_deviation eval_position_tether_deviation(const tether_restraint& tether,
                                                        const vec& coord) {
	return eval_flat_bottom_deviation((coord - tether.ref).norm(), tether.tol, tether.k);
}

// Computes flat-bottom quadratic penalty energy for all restraints,
// and accumulates the penalty gradient into minus_forces (which holds +dE/dx).
// Returns the total penalty energy to be added to the system energy.
fl eval_tether_deriv(const std::vector<tether_restraint>& tethers,
                     const vecv& coords,
                     vecv& minus_forces);

#endif
