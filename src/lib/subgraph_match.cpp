#include "subgraph_match.h"

#include <queue>

void query_graph::build_adjacency() {
	adj.assign(atoms.size(), std::vector<std::pair<int, int> >());
	for (sz bi = 0; bi < bonds.size(); ++bi) {
		const query_bond& b = bonds[bi];
		adj[b.a].push_back(std::make_pair(b.b, (int)bi));
		adj[b.b].push_back(std::make_pair(b.a, (int)bi));
	}
}

query_graph query_graph_from_mol2(const mol2_molecule& scaffold) {
	query_graph q;
	q.atoms.resize(scaffold.atoms.size());
	for (sz i = 0; i < scaffold.atoms.size(); ++i)
		q.atoms[i].element = scaffold.atoms[i].element;
	q.bonds.resize(scaffold.bonds.size());
	for (sz i = 0; i < scaffold.bonds.size(); ++i) {
		q.bonds[i].a = scaffold.bonds[i].a;
		q.bonds[i].b = scaffold.bonds[i].b;
		q.bonds[i].order = scaffold.bonds[i].order;
		q.bonds[i].aromatic = scaffold.bonds[i].aromatic;
	}
	q.build_adjacency();
	return q;
}

static bool element_matches(const std::string& query_elem, const std::string& target_elem) {
	if (query_elem.empty() || query_elem == "*")
		return true;
	return query_elem == target_elem;
}

// Whether a strict-mode query bond is compatible with the mapped target bond.
// Aromatic dominates: if either side is aromatic, both must be; otherwise the plain
// integer orders must agree.
static bool bond_compatible_strict(const query_bond& qb, const mol2_bond& tb) {
	if (qb.aromatic || tb.aromatic)
		return qb.aromatic == tb.aromatic;
	return qb.order == tb.order;
}

// Orders query atoms so that (within each connected component) every atom after the
// first has at least one earlier neighbor. This makes candidate pruning effective:
// a new atom's bonds to already-mapped atoms constrain it immediately.
static std::vector<int> connected_match_order(const query_graph& q) {
	int n = (int)q.atoms.size();
	std::vector<int> order;
	order.reserve(n);
	std::vector<char> visited(n, 0);
	for (int start = 0; start < n; ++start) {
		if (visited[start])
			continue;
		std::queue<int> bfs;
		bfs.push(start);
		visited[start] = 1;
		while (!bfs.empty()) {
			int u = bfs.front();
			bfs.pop();
			order.push_back(u);
			for (sz e = 0; e < q.adj[u].size(); ++e) {
				int v = q.adj[u][e].first;
				if (!visited[v]) {
					visited[v] = 1;
					bfs.push(v);
				}
			}
		}
	}
	return order;
}

namespace {
	struct matcher {
		const query_graph& q;
		const mol2_molecule& t;
		match_mode mode;
		const std::vector<int>& order;
		std::vector<int>& mapping;      // query atom -> target atom (-1 = unassigned)
		std::vector<char>& used_target; // target atom already used?
		std::vector<std::vector<int> >& results;

		matcher(const query_graph& q_, const mol2_molecule& t_, match_mode mode_,
		        const std::vector<int>& order_, std::vector<int>& mapping_,
		        std::vector<char>& used_target_, std::vector<std::vector<int> >& results_)
			: q(q_), t(t_), mode(mode_), order(order_), mapping(mapping_),
			  used_target(used_target_), results(results_) {}

		// Can query atom `qa` map to target atom `ta` given the assignments so far?
		bool feasible(int qa, int ta) const {
			if (used_target[ta])
				return false;
			if (!element_matches(q.atoms[qa].element, t.atoms[ta].element))
				return false;
			// Every already-mapped query neighbor must be bonded to `ta` in the target.
			for (sz e = 0; e < q.adj[qa].size(); ++e) {
				int qn = q.adj[qa][e].first;
				if (mapping[qn] < 0)
					continue;
				int tb = t.bond_between(ta, mapping[qn]);
				if (tb < 0)
					return false;
				if (mode == MATCH_STRICT_BONDS &&
				    !bond_compatible_strict(q.bonds[q.adj[qa][e].second], t.bonds[tb]))
					return false;
			}
			return true;
		}

		void recurse(sz depth) {
			if (depth == order.size()) {
				results.push_back(mapping);
				return;
			}
			int qa = order[depth];
			for (sz ta = 0; ta < t.atoms.size(); ++ta) {
				if (!feasible(qa, (int)ta))
					continue;
				mapping[qa] = (int)ta;
				used_target[ta] = 1;
				recurse(depth + 1);
				mapping[qa] = -1;
				used_target[ta] = 0;
			}
		}
	};
}

std::vector<std::vector<int> > find_subgraph_matches(const query_graph& q,
                                                     const mol2_molecule& target,
                                                     match_mode mode) {
	std::vector<std::vector<int> > results;
	if (q.atoms.empty())
		return results;

	std::vector<int> order = connected_match_order(q);
	std::vector<int> mapping(q.atoms.size(), -1);
	std::vector<char> used_target(target.atoms.size(), 0);

	matcher m(q, target, mode, order, mapping, used_target, results);
	m.recurse(0);
	return results;
}
