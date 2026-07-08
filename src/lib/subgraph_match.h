#ifndef VINA_SUBGRAPH_MATCH_H
#define VINA_SUBGRAPH_MATCH_H

#include <string>
#include <vector>
#include <utility>
#include "mol2.h"

// Subgraph (monomorphism) matcher for scaffold matching in --prepare_tether.
//
// Given a query graph (the scaffold fragment) and a target molecule, it returns
// ALL mappings query-atom -> target-atom, including symmetry-equivalent ones.
//
// Matching rule:
//   - atoms match by ELEMENT (a query element of "*" or "" matches any element);
//   - bonds match by CONNECTIVITY (each query bond must map to an existing target
//     bond); MATCH_STRICT_BONDS additionally requires bond order / aromatic flag
//     to agree. Default (element + connectivity) is the robust rule that avoids
//     Kekule/aromatic mismatch problems.
// It is a monomorphism, not an induced-subgraph match: the target may have extra
// bonds among mapped atoms.

struct query_atom {
	std::string element; // element to match; "*" or "" means "any element"
};

struct query_bond {
	int  a;        // 0-based query atom index (endpoint 1)
	int  b;        // 0-based query atom index (endpoint 2)
	int  order;    // bond order (only consulted in MATCH_STRICT_BONDS)
	bool aromatic; // aromatic flag (only consulted in MATCH_STRICT_BONDS)
};

struct query_graph {
	std::vector<query_atom> atoms;
	std::vector<query_bond> bonds;
	std::vector<std::vector<std::pair<int, int> > > adj; // adj[i] = (neighbor, bond_index)
	void build_adjacency();
};

enum match_mode {
	MATCH_ELEMENT_CONNECTIVITY, // default: element on nodes, connectivity on bonds
	MATCH_STRICT_BONDS          // also require bond order / aromatic flag to match
};

// Builds a query graph from a scaffold read as a mol2 molecule (Stage 1).
query_graph query_graph_from_mol2(const mol2_molecule& scaffold);

// Returns every mapping (query atom index -> target atom index). Empty if none.
std::vector<std::vector<int> > find_subgraph_matches(const query_graph& q,
                                                     const mol2_molecule& target,
                                                     match_mode mode);

#endif
