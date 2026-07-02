/*

   Copyright (c) 2006-2010, The Scripps Research Institute

   Licensed under the Apache License, Version 2.0 (the "License");
   you may not use this file except in compliance with the License.
   You may obtain a copy of the License at

       http://www.apache.org/licenses/LICENSE-2.0

   Unless required by applicable law or agreed to in writing, software
   distributed under the License is distributed on an "AS IS" BASIS,
   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
   See the License for the specific language governing permissions and
   limitations under the License.

   Author: Dr. Oleg Trott <ot14@columbia.edu>, 
           The Olson Lab, 
           The Scripps Research Institute

*/

#include "quasi_newton.h"
#include "bfgs.h"
#include "dihedral_tether.h"


struct quasi_newton_aux {
    model* m;
    const precalculate_byatom* p;
    const igrid* ig;
    const vec v;

    quasi_newton_aux(model* m_, const precalculate_byatom* p_, const igrid* ig_, const vec& v_) : m(m_), p(p_), ig(ig_), v(v_) {}
    
    fl operator()(const conf& c, change& g) {
        // Before evaluating conf, we have to update model
        m->set(c);
        fl tmp = m->eval_deriv(*p, *ig, v, g);
        // Dihedral tether: applied HERE (not inside eval_deriv) because the
        // torsion values live in the conf `c`, which the model does not
        // store -- eval_deriv sees only Cartesian coords. Here both the
        // torsion values (c.ligands[0].torsions) and the torsion gradient
        // slot (g.ligands[0].torsions), already populated by ligands.derivative,
        // are in scope, so we add the flat-bottom angular penalty to both.
        // Empty restraint list => this branch is skipped => byte-identical to stock.
        // Applies to the primary ligand (ligands[0]).
        if (m->has_dihedral_tethers() && !g.ligands.empty())
            tmp += eval_dihedral_tether_deriv(m->dihedral_tethers(),
                                              c.ligands[0].torsions,
                                              g.ligands[0].torsions);
        return tmp;
    }
};

void quasi_newton::operator()(model& m, const precalculate_byatom& p, const igrid& ig, output_type& out, change& g, const vec& v, int& evalcount) const { // g must have correct size
    quasi_newton_aux aux(&m, &p, &ig, v);

    fl res = bfgs(aux, out.c, g, max_steps, average_required_improvement, 10, evalcount);

    // Update model a last time after optimization
    m.set(out.c);
    out.e = res;
}
