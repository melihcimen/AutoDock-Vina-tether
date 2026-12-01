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

#include "vina.h"
#include "scoring_function.h"
#include "precalculate.h"
#include <cmath>
#include <limits>
#include <locale>
#include <tuple>
#include <unordered_map>


void Vina::cite() {
	const std::string cite_message = "\
#################################################################\n\
# If you used AutoDock Vina in your work, please cite:          #\n\
#                                                               #\n\
# J. Eberhardt, D. Santos-Martins, A. F. Tillack, and S. Forli  #\n\
# AutoDock Vina 1.2.0: New Docking Methods, Expanded Force      #\n\
# Field, and Python Bindings, J. Chem. Inf. Model. (2021)       #\n\
# DOI 10.1021/acs.jcim.1c00203                                  #\n\
#                                                               #\n\
# O. Trott, A. J. Olson,                                        #\n\
# AutoDock Vina: improving the speed and accuracy of docking    #\n\
# with a new scoring function, efficient optimization and       #\n\
# multithreading, J. Comp. Chem. (2010)                         #\n\
# DOI 10.1002/jcc.21334                                         #\n\
#                                                               #\n\
# Please see https://github.com/ccsb-scripps/AutoDock-Vina for  #\n\
# more information.                                             #\n\
#################################################################\n";

	std::cout << cite_message << '\n';
}

int Vina::generate_seed(const int seed) {
	// Seed generator, if the global seed (m_seed) was defined to 0
	// it seems that we want to generate random seed, otherwise it means
	// that we want to use a particular seed.
	if (seed == 0) {
		return auto_seed();
	} else {
		return seed;
	}
}

void Vina::set_receptor(const std::string& rigid_name, const std::string& flex_name) {
	// Read the receptor PDBQT file
	/* CONDITIONS:
		- 1. AD4/Vina rigid  NO, flex  NO: FAIL
		- 2. AD4      rigid YES, flex YES: FAIL
		- 3. AD4      rigid YES, flex  NO: FAIL
		- 4. AD4      rigid  NO, flex YES: SUCCESS (need to read maps later)
		- 5. Vina     rigid YES, flex YES: SUCCESS
		- 6. Vina     rigid YES, flex  NO: SUCCESS
		- 7. Vina     rigid  NO, flex YES: SUCCESS (need to read maps later)
	*/
	if (rigid_name.empty() && flex_name.empty() && m_sf_choice == SF_VINA) {
		// CONDITION 1
		std::cerr << "ERROR: No (rigid) receptor or flexible residues were specified. (vina.cpp)\n";
		exit(EXIT_FAILURE);
	} else if (m_sf_choice == SF_AD42 && !rigid_name.empty()) {
		// CONDITIONS 2, 3
		std::cerr << "ERROR: Only flexible residues allowed with the AD4 scoring function. No (rigid) receptor.\n";
		exit(EXIT_FAILURE);
	}

	// CONDITIONS 4, 5, 6, 7 (rigid_name and flex_name are empty strings per default)
	m_receptor = parse_receptor_pdbqt(rigid_name, flex_name, m_scoring_function->get_atom_typing());

	m_model = m_receptor;
	m_receptor_initialized = true;
	// If we are reading another receptor we should not consider the ligand and the map as initialized anymore
	m_ligand_initialized = false;
	m_map_initialized = false;
}

void Vina::set_ligand_from_string(const std::string& ligand_string) {
	// Read ligand PDBQT string and add it to the model
	if (ligand_string.empty()) {
		std::cerr << "ERROR: Cannot read ligand file. Ligand string is empty.\n";
		exit(EXIT_FAILURE);
	}

	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	if (!m_receptor_initialized) {
		// This situation will happen if we don't need a receptor and we are using affinity maps
		model m(atom_typing);
		m_model = m;
		m_receptor = m;
	} else {
		// Replace current model with receptor and reinitialize poses
		m_model = m_receptor;
	}

	// ... and add ligand to the model
	m_model.append(parse_ligand_pdbqt_from_string(ligand_string, atom_typing));

	// Because we precalculate ligand atoms interactions
	precalculate_byatom precalculated_byatom(*m_scoring_function, m_model);

	// Check that all atom types are in the grid (if initialized)
	if (m_map_initialized) {
		szv atom_types = m_model.get_movable_atom_types(atom_typing);

		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			if(!m_grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		} else {
			if(!m_ad4grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		}
	}

	// Store in Vina object
	output_container poses;
	m_poses = poses;
	m_precalculated_byatom = precalculated_byatom;
	m_ligand_initialized = true;
}

void Vina::set_ligand_from_string(const std::vector<std::string>& ligand_string) {
	// Read ligand PDBQT strings and add them to the model
	if (ligand_string.empty()) {
		std::cerr << "ERROR: Cannot read ligand list. Ligands list is empty.\n";
		exit(EXIT_FAILURE);
	}

	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	if (!m_receptor_initialized) {
		// This situation will happen if we don't need a receptor and we are using affinity maps
		model m(atom_typing);
		m_model = m;
		m_receptor = m;
	} else {
		// Replace current model with receptor and reinitialize poses
		m_model = m_receptor;
	}

	VINA_RANGE(i, 0, ligand_string.size())
		m_model.append(parse_ligand_pdbqt_from_string(ligand_string[i], atom_typing));

	// Because we precalculate ligand atoms interactions
	precalculate_byatom precalculated_byatom(*m_scoring_function, m_model);

	// Check that all atom types are in the grid (if initialized)
	if (m_map_initialized) {
		szv atom_types = m_model.get_movable_atom_types(atom_typing);

		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			if(!m_grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		} else {
			if(!m_ad4grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		}
	}

	// Store in Vina object
	output_container poses;
	m_poses = poses;
	m_precalculated_byatom = precalculated_byatom;
	m_ligand_initialized = true;
}

void Vina::set_ligand_from_file(const std::string& ligand_name) {
	set_ligand_from_string(get_file_contents(ligand_name));
}

void Vina::set_ligand_from_file(const std::vector<std::string>& ligand_name) {
	std::vector<std::string> ligand_string;

	VINA_RANGE(i, 0, ligand_name.size())
		ligand_string.push_back(get_file_contents(ligand_name[i]));

	set_ligand_from_string(ligand_string);
}

/*
void Vina::set_ligand(OpenBabel::OBMol* mol) {
	// Add OBMol to the model
	OpenBabel::OBConversion conv;
	conv.SetOutFormat("PDBQT");
	set_ligand_from_string(conv.WriteString(mol));
}

void Vina::set_ligand(std::vector<OpenBabel::OBMol*> mol) {
	// Add OBMols to the model
	std::vector<std::string> ligand_string;

	OpenBabel::OBConversion conv;
	conv.SetOutFormat("PDBQT");

	VINA_RANGE(i, 0, ligand_name.size())
		ligand_string.push_back(conv.WriteString(mol[i]));

	set_ligand_from_string(ligand_string);
}
*/

void Vina::set_vina_weights(double weight_gauss1, double weight_gauss2, double weight_repulsion,
							double weight_hydrophobic, double weight_hydrogen, double weight_glue,
							double weight_rot) {
	flv weights;

	if (m_sf_choice == SF_VINA) {
		weights.push_back(weight_gauss1);
		weights.push_back(weight_gauss2);
		weights.push_back(weight_repulsion);
		weights.push_back(weight_hydrophobic);
		weights.push_back(weight_hydrogen);
		weights.push_back(weight_glue);
		weights.push_back(5 * weight_rot / 0.1 - 1);

		// Store in Vina object
		m_weights = weights;

		// Since we set (different) weights, we automatically initialize the forcefield
		set_forcefield();
	}
}

void Vina::set_vinardo_weights(double weight_gauss1, double weight_repulsion,
							   double weight_hydrophobic, double weight_hydrogen, double weight_glue,
							   double weight_rot) {
	flv weights;

	if (m_sf_choice == SF_VINARDO) {
		weights.push_back(weight_gauss1);
		weights.push_back(weight_repulsion);
		weights.push_back(weight_hydrophobic);
		weights.push_back(weight_hydrogen);
		weights.push_back(weight_glue);
		weights.push_back(5 * weight_rot / 0.1 - 1);

		// Store in Vina object
		m_weights = weights;

		// Since we set (different) weights, we automatically initialize the forcefield
		set_forcefield();
	}
}

void Vina::set_ad4_weights(double weight_ad4_vdw , double weight_ad4_hb,
						   double weight_ad4_elec, double weight_ad4_dsolv,
						   double weight_glue, double weight_ad4_rot) {
	flv weights;

	if (m_sf_choice == SF_AD42) {
		weights.push_back(weight_ad4_vdw);
		weights.push_back(weight_ad4_hb);
		weights.push_back(weight_ad4_elec);
		weights.push_back(weight_ad4_dsolv);
		weights.push_back(weight_glue);
		weights.push_back(weight_ad4_rot);

		// Store in Vina object
		m_weights = weights;

		// Since we set (different) weights, we automatically initialize the forcefield
		set_forcefield();
	}
}

void Vina::set_forcefield() {
    // Store in Vina object
    m_scoring_function = std::make_shared<ScoringFunction>(m_sf_choice, m_weights);
}

std::vector<double> Vina::grid_dimensions_from_ligand(double buffer_size) {
	std::vector<double> box_dimensions(6, 0);
	std::vector<double> box_center(3, 0);
	std::vector<double> max_distance(3, 0);

	// The center of the ligand will be the center of the box
	box_center = m_model.center();

	// Get the furthest atom coordinates from the center in each dimensions
	VINA_FOR(i, m_model.num_movable_atoms()) {
		const vec& atom_coords = m_model.get_coords(i);

		VINA_FOR_IN(j, atom_coords) {
			double distance = std::fabs(box_center[j] - atom_coords[j]);

			if (max_distance[j] < distance)
				max_distance[j] = distance;
		}
	}

	// Get the final dimensions of the box
	box_dimensions[0] = box_center[0];
	box_dimensions[1] = box_center[1];
	box_dimensions[2] = box_center[2];
	box_dimensions[3] = std::ceil((max_distance[0] + buffer_size) * 2);
	box_dimensions[4] = std::ceil((max_distance[1] + buffer_size) * 2);
	box_dimensions[5] = std::ceil((max_distance[2] + buffer_size) * 2);

	return box_dimensions;
}

void Vina::compute_vina_maps(double center_x, double center_y, double center_z, double size_x, double size_y, double size_z, double granularity, bool force_even_voxels) {
	// Setup the search box
	// Check first that the receptor was added
	if (m_sf_choice == SF_AD42) {
		throw vina_runtime_error("Cannot compute Vina affinity maps using the AD4 scoring function.");
	} else if (!m_receptor_initialized) {
		// m_model
		throw vina_runtime_error("Cannot compute Vina or Vinardo affinity maps. The (rigid) receptor was not initialized.");
	} else if (size_x <= 0 || size_y <= 0 || size_z <= 0) {
		throw vina_runtime_error("Grid box dimensions must be greater than 0 Angstrom");
	} else if (size_x * size_y * size_z > 27e3) {
		std::cerr << "WARNING: Search space volume is greater than 27000 Angstrom^3 (See FAQ)\n";
	}

	grid_dims gd;
	vec span(size_x, size_y, size_z);
	vec center(center_x, center_y, center_z);
	const fl slope = 1e6; // FIXME: too large? used to be 100
	szv atom_types;
	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	/* Atom types initialization
	If a ligand was defined before, we only use those present in the ligand
	otherwise we use all the atom types present in the forcefield
	*/
	if (m_ligand_initialized)
		atom_types = m_model.get_movable_atom_types(atom_typing);
	else
		atom_types = m_scoring_function->get_atom_types();

	// Grid dimensions
	VINA_FOR_IN(i, gd) {
		gd[i].n_voxels = sz(std::ceil(span[i] / granularity));

		// If odd n_voxels increment by 1
		if (force_even_voxels && (gd[i].n_voxels % 2 == 1))
			// because sample points (npts) == n_voxels + 1
			gd[i].n_voxels += 1;

		fl real_span = granularity * gd[i].n_voxels;
		gd[i].begin = center[i] - real_span / 2;
		gd[i].end = gd[i].begin + real_span;
	}

	// Initialize the scoring function
	precalculate precalculated_sf(*m_scoring_function);
	// Store it now in Vina object because of non_cache
	m_precalculated_sf = precalculated_sf;

	if (m_sf_choice == SF_VINA)
		doing("Computing Vina grid", m_verbosity, 0);
	else
		doing("Computing Vinardo grid", m_verbosity, 0);

	// Compute the Vina grids
	cache grid(gd, slope);
	grid.populate(m_model, precalculated_sf, atom_types);

	done(m_verbosity, 0);

	// create non_cache for scoring with explicit receptor atoms (instead of grids)
	if (!m_no_refine) {
		non_cache nc(m_model, gd, &m_precalculated_sf, slope);
		m_non_cache = nc;
	}

	// Store in Vina object
	m_grid = grid;
	m_map_initialized = true;
}

void Vina::load_maps(std::string maps) {
	const fl slope = 1e6; // FIXME: too large? used to be 100
	grid_dims gd;

	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		doing("Reading Vina maps", m_verbosity, 0);
		cache grid(slope);
		grid.read(maps);
		done(m_verbosity, 0);
		m_grid = grid;
	} else {
		doing("Reading AD4.2 maps", m_verbosity, 0);
		ad4cache grid(slope);
		grid.read(maps);
		done(m_verbosity, 0);
		m_ad4grid = grid;
	}

	// Check that all the affinity map are present for ligands/flex residues (if initialized already)
	if (m_ligand_initialized) {
		atom_type::t atom_typing = m_scoring_function->get_atom_typing();
		szv atom_types = m_model.get_movable_atom_types(atom_typing);

		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			if(!m_grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		} else {
			if(!m_ad4grid.are_atom_types_grid_initialized(atom_types))
				exit(EXIT_FAILURE);
		}
	}

	// Store in Vina object
	m_map_initialized = true;
}

void Vina::write_maps(const std::string& map_prefix, const std::string& gpf_filename,
					  const std::string& fld_filename, const std::string& receptor_filename) {
	if (!m_map_initialized) {
		throw vina_runtime_error("Cannot write affinity maps. Affinity maps were not initialized.");
	}

	szv atom_types;
	atom_type::t atom_typing = m_scoring_function->get_atom_typing();

	if (m_ligand_initialized)
		atom_types = m_model.get_movable_atom_types(atom_typing);
	else
		atom_types = m_scoring_function->get_atom_types();

	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		doing("Writing Vina maps", m_verbosity, 0);
		m_grid.write(map_prefix, atom_types, gpf_filename, fld_filename, receptor_filename);
		done(m_verbosity, 0);
	} else {
		// Add electrostatics and desolvation maps
		atom_types.push_back(AD_TYPE_SIZE);
		atom_types.push_back(AD_TYPE_SIZE + 1);
		doing("Writing AD4.2 maps", m_verbosity, 0);
		m_ad4grid.write(map_prefix, atom_types, gpf_filename, fld_filename, receptor_filename);
		done(m_verbosity, 0);
	}
}

double Vina::pose_energy_limit(double energy_range) const {
	double best_energy = m_poses[0].e;
	if (m_tether_order_applied)
		for (const auto& pose : m_poses)
			best_energy = std::min(best_energy, pose.e);
	return best_energy + energy_range;
}

std::vector< std::vector<double> > Vina::get_poses_coordinates(int how_many, double energy_range) {
	int n = 0;
	std::vector< std::vector<double> > coordinates;

	if (how_many < 0) {
		throw vina_runtime_error("number of poses asked must be greater than zero.");
	}

	if (energy_range < 0) {
		throw vina_runtime_error("energy range must be greater than zero.");
	}

	if (!m_poses.empty()) {
		const double energy_limit = pose_energy_limit(energy_range);

		VINA_FOR_IN(i, m_poses) {
			/* Stop if:
				- We wrote the number of conf asked
				- If there is no conf to write
				- The energy of the current conf is superior than best_energy + energy_range
			*/
			if (n >= how_many)
				break;
			if (!not_max(m_poses[i].e) || m_poses[i].e > energy_limit) {
				if (m_tether_order_applied) continue;
				break;
			}

			// Push the current pose to model
			m_model.set(m_poses[i].c);
			coordinates.push_back(m_model.get_ligand_coords());

			n++;
		}

		// Push back the best conf in model
		m_model.set(m_poses[0].c);
	} else {
		std::cerr << "WARNING: Could not find any pose coordinaates.\n";
	}

	return coordinates;
}

std::vector< std::vector<double> > Vina::get_poses_energies(int how_many, double energy_range) {
	int n = 0;
	std::vector< std::vector<double> > energies;

	if (how_many < 0) {
		throw vina_runtime_error("number of poses asked must be greater than zero.");
	}

	if (energy_range < 0) {
		throw vina_runtime_error("energy range must be greater than zero.");
	}

	if (!m_poses.empty()) {
		const double energy_limit = pose_energy_limit(energy_range);

		VINA_FOR_IN(i, m_poses) {
			/* Stop if:
				- We wrote the number of conf asked
				- If there is no conf to write
				- The energy of the current conf is superior than best_energy + energy_range
			*/
			if (n >= how_many)
				break;
			if (!not_max(m_poses[i].e) || m_poses[i].e > energy_limit) {
				if (m_tether_order_applied) continue;
				break;
			}

			// Push the current pose to model
			energies.push_back({m_poses[i].e,
								m_poses[i].inter, m_poses[i].intra,
								m_poses[i].conf_independent, m_poses[i].unbound});

			n++;
		}
	} else {
		std::cerr << "WARNING: Could not find any pose energies.\n";
	}

	return energies;
}

std::string Vina::vina_remarks(output_type &pose, fl lb, fl ub) {
	std::ostringstream remark;

	remark.setf(std::ios::fixed, std::ios::floatfield);
	remark.setf(std::ios::showpoint);

	remark << "REMARK VINA RESULT: "
		   << std::setw(9) << std::setprecision(3) << pose.e
		   << "  " << std::setw(9) << std::setprecision(3) << lb
		   << "  " << std::setw(9) << std::setprecision(3) << ub
		   << '\n';

	remark << tether_deviation_remarks(pose.c);
	remark << "REMARK INTER + INTRA:    " << std::setw(12) << std::setprecision(3) << pose.total << "\n";
	remark << "REMARK INTER:            " << std::setw(12) << std::setprecision(3) << pose.inter << "\n";
	remark << "REMARK INTRA:            " << std::setw(12) << std::setprecision(3) << pose.intra << "\n";
	if (m_sf_choice == SF_AD42)
		remark << "REMARK CONF_INDEPENDENT: " << std::setw(12) << std::setprecision(3) << pose.conf_independent << "\n";
	remark << "REMARK UNBOUND:          " << std::setw(12) << std::setprecision(3) << pose.unbound << "\n";

	return remark.str();
}

std::string Vina::get_poses(int how_many, double energy_range) {
	int n = 0;
	std::ostringstream out;
	std::string remarks;

	if (how_many < 0) {
		throw vina_runtime_error("number of poses written must be greater than zero.");
	}

	if (energy_range < 0) {
		throw vina_runtime_error("energy range must be greater than zero.");
	}

	if (!m_poses.empty()) {
		const double energy_limit = pose_energy_limit(energy_range);

		VINA_FOR_IN(i, m_poses) {
			/* Stop if:
				- We wrote the number of conf asked
				- If there is no conf to write
				- The energy of the current conf is superior than best_energy + energy_range
			*/
			if (n >= how_many)
				break;
			if (!not_max(m_poses[i].e) || m_poses[i].e > energy_limit) {
				if (m_tether_order_applied) continue;
				break;
			}

			// Push the current pose to model
			m_model.set(m_poses[i].c);

			// Write conf. Prepend tether provenance (empty if nothing tethered,
			// keeping untethered output byte-identical).
			remarks = tether_remarks() + vina_remarks(m_poses[i], m_poses[i].lb, m_poses[i].ub);
			out << m_model.write_model(n + 1, remarks);

			n++;
		}

		// Push back the best conf in model
		m_model.set(m_poses[0].c);

	} else {
		std::cerr << "WARNING: Could not find any poses. No poses were written.\n";
	}

	return out.str();
}

void Vina::write_poses(const std::string& output_name, int how_many, double energy_range) {
	std::string out;

	if (!m_poses.empty()) {
		// Open output file
		ofile f(make_path(output_name));
		out = get_poses(how_many, energy_range);
		f << out;
	} else {
		std::cerr << "WARNING: Could not find any poses. No poses were written.\n";
	}
}

void Vina::write_pose(const std::string& output_name, const std::string& remark) {
	std::ostringstream format_remark;
	format_remark.setf(std::ios::fixed, std::ios::floatfield);
	format_remark.setf(std::ios::showpoint);

	// Add REMARK keyword to be PDB valid
	if(!remark.empty()){
		format_remark << "REMARK " << remark << " \n";
	}

	ofile f(make_path(output_name));
	// Prepend tether provenance (empty if nothing tethered).
	m_model.write_structure(f, tether_remarks() + format_remark.str());
}

void Vina::randomize(const int max_steps) {
	// Randomize ligand/flex residues conformation
	// Check the box was defined
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do ligand randomization. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do ligand randomization. Affinity maps were not initialized.");
	}

	conf c;
	int seed = generate_seed();
	double penalty = 0;
	double best_clash_penalty = 0;
	std::stringstream sstm;
	rng generator(static_cast<rng::result_type>(seed));

	// It's okay to take the initial conf since we will randomize it
	conf init_conf = m_model.get_initial_conf();
	conf best_conf = init_conf;

	sstm << "Randomize conformation (random seed: " << seed << ")";
	doing(sstm.str(), m_verbosity, 0);
	VINA_FOR(i, max_steps) {
		c = init_conf;
		c.randomize(m_grid.corner1(), m_grid.corner2(), generator);
		m_model.set(c);
		penalty = m_model.clash_penalty();

		if (i == 0 || penalty < best_clash_penalty) {
			best_conf = c;
			best_clash_penalty = penalty;
		}
	}
	done(m_verbosity, 0);

	m_model.set(best_conf);

	if (m_verbosity > 1) {
		std::cout << "Clash penalty: " << best_clash_penalty << "\n";
	}
}

void Vina::show_score(const std::vector<double> energies) {
	std::cout << "Estimated Free Energy of Binding   : " << std::fixed << std::setprecision(3) << energies[0] << " (kcal/mol) [=(1)+(2)+(3)-(4)]\n";
	std::cout << "(1) Final Intermolecular Energy    : " << std::fixed << std::setprecision(3) << energies[1] + energies[2] << " (kcal/mol)\n";
	std::cout << "    Ligand - Receptor              : " << std::fixed << std::setprecision(3) << energies[1] << " (kcal/mol)\n";
	std::cout << "    Ligand - Flex side chains      : " << std::fixed << std::setprecision(3) << energies[2] << " (kcal/mol)\n";
	std::cout << "(2) Final Total Internal Energy    : " << std::fixed << std::setprecision(3) << energies[3] + energies[4] + energies[5] << " (kcal/mol)\n";
	std::cout << "    Ligand                         : " << std::fixed << std::setprecision(3) << energies[5] << " (kcal/mol)\n";
	std::cout << "    Flex   - Receptor              : " << std::fixed << std::setprecision(3) << energies[3] << " (kcal/mol)\n";
	std::cout << "    Flex   - Flex side chains      : " << std::fixed << std::setprecision(3) << energies[4] << " (kcal/mol)\n";
	std::cout << "(3) Torsional Free Energy          : " << std::fixed << std::setprecision(3) << energies[6] << " (kcal/mol)\n";
	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		std::cout << "(4) Unbound System's Energy        : " << std::fixed << std::setprecision(3) << energies[7] << " (kcal/mol)\n";
	} else {
		std::cout << "(4) Unbound System's Energy [=(2)] : " << std::fixed << std::setprecision(3) << energies[7] << " (kcal/mol)\n";
	}
}

std::vector<double> Vina::score(double intramolecular_energy) {
	// Score the current conf in the model
	double total = 0;
	double inter = 0;
	double intra = 0;
	double all_grids = 0; // ligand & flex
	double lig_grids = 0;
	double flex_grids = 0;
	double lig_intra = 0;
	double conf_independent = 0;
	double inter_pairs = 0;
	double intra_pairs = 0;
	const vec authentic_v(1000, 1000, 1000);
	std::vector<double> energies;

	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		// Inter
		if (m_no_refine || !m_receptor_initialized)
			all_grids = m_grid.eval(m_model, authentic_v[1]); // [1] ligand & flex -- grid
		else
			all_grids = m_non_cache.eval(m_model, authentic_v[1]); // [1] ligand & flex -- grid
		inter_pairs = m_model.eval_inter(m_precalculated_byatom, authentic_v); // [1] ligand -- flex
		// Intra
		if (m_no_refine || !m_receptor_initialized)
			flex_grids = m_grid.eval_intra(m_model, authentic_v[1]); // [1] flex -- grid
		else
			flex_grids = m_non_cache.eval_intra(m_model, authentic_v[1]); // [1] flex -- grid
		intra_pairs = m_model.evalo(m_precalculated_byatom, authentic_v); // [1] flex_i -- flex_i and flex_i -- flex_j
		lig_grids = all_grids - flex_grids;
		inter = lig_grids + inter_pairs;
		lig_intra = m_model.evali(m_precalculated_byatom, authentic_v); // [2] ligand_i -- ligand_i
		intra = flex_grids + intra_pairs + lig_intra;
		// Total
		total = m_scoring_function->conf_independent(m_model, inter + intra - intramolecular_energy); // we pass intermolecular energy from the best pose
		// Torsion, we want to know how much torsion penalty was added to the total energy
		conf_independent = total - (inter + intra - intramolecular_energy);
	} else {
		// Inter
		lig_grids = m_ad4grid.eval(m_model, authentic_v[1]); // [1] ligand -- grid
		inter_pairs = m_model.eval_inter(m_precalculated_byatom, authentic_v); // [1] ligand -- flex
		inter = lig_grids + inter_pairs;
		// Intra
		flex_grids = m_ad4grid.eval_intra(m_model, authentic_v[1]); // [1] flex -- grid
		intra_pairs = m_model.evalo(m_precalculated_byatom, authentic_v); // [1] flex_i -- flex_i and flex_i -- flex_j
		lig_intra = m_model.evali(m_precalculated_byatom, authentic_v); // [2] ligand_i -- ligand_i
		intra = flex_grids + intra_pairs + lig_intra;
		// Torsion
		conf_independent = m_scoring_function->conf_independent(m_model, 0); // [3] we can pass e=0 because we do not modify the energy like in vina
		// Total
		total = inter + conf_independent; // (+ intra - intra)
	}

	energies.push_back(total);
	energies.push_back(lig_grids);
	energies.push_back(inter_pairs);
	energies.push_back(flex_grids);
	energies.push_back(intra_pairs);
	energies.push_back(lig_intra);
	energies.push_back(conf_independent);

	if (m_sf_choice == SF_VINA  || m_sf_choice == SF_VINARDO) {
		energies.push_back(intramolecular_energy);
	} else {
		energies.push_back(intra);
	}

	return energies;
}

std::vector<double> Vina::score() {
	// Score the current conf in the model
	// Check if ff and ligand were initialized
	// Check if the ligand is not outside the box
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot score the pose. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot score the pose. Affinity maps were not initialized.");
	} else if (!m_grid.is_in_grid(m_model)) {
		throw vina_runtime_error("The ligand is outside the grid box. Increase the size of the grid box or center it accordingly around the ligand.");
	}

	double intramolecular_energy = 0;
	const vec authentic_v(1000, 1000, 1000);

	if(m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		intramolecular_energy = m_model.eval_intramolecular(m_precalculated_byatom, m_grid, authentic_v);
	}

	std::vector<double> energies = score(intramolecular_energy);
	return energies;
}

double Vina::add_tether(int atom, double x, double y, double z, double k, double tol) {
	// Validate: ligand must be initialized so we know how many movable atoms exist
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot add tether: ligand not initialized. Load the ligand first.");
	}
	// Validate: atom index must be within movable atom range
	if (atom < 0 || (sz)atom >= m_model.num_movable_atoms_for_tether()) {
		throw vina_runtime_error("Tether atom index out of range for movable atoms.");
	}
	if (!std::isfinite(k) || k < 0) {
		throw vina_runtime_error("Tether force constant k must be finite and >= 0.");
	}
	if (!std::isfinite(tol) || tol < 0) {
		throw vina_runtime_error("Tether tolerance tol must be finite and >= 0.");
	}
	const std::vector<tether_restraint>& existing = m_model.tethers();
	VINA_FOR_IN(i, existing) {
		if (existing[i].atom == (sz)atom) {
			throw vina_runtime_error("Movable atom " + std::to_string(atom)
			                         + " already has a position tether attached.");
		}
	}
	tether_restraint t;
	t.atom = (sz)atom;
	t.ref = vec(x, y, z);
	t.k = k;
	t.tol = tol;
	m_model.add_tether(t);

	// Report to the user which atom was resolved, so they can verify it's the intended one.
	// Print the atom's current coordinates.
	vec c = m_model.get_coords(atom);
	if (m_verbosity > 0) {
		std::cout << "Tether added: atom " << atom
		          << " at current coords (" << c[0] << ", " << c[1] << ", " << c[2] << ")"
		          << " tethered to reference (" << x << ", " << y << ", " << z << ")"
		          << " with k=" << k << " tol=" << tol << "\n";
	}
	return std::sqrt(vec_distance_sqr(c, t.ref));
}

void Vina::add_tethers_from_reference(const std::vector<tether_reference_atom>& refs,
                                      double k, double global_tol, double resolve_tol,
                                      double ambiguity_tol) {
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot add tethers: ligand not initialized. Load the ligand first.");
	}
	if (!std::isfinite(k) || k < 0) {
		throw vina_runtime_error("Tether force constant k must be finite and >= 0.");
	}
	if (!std::isfinite(global_tol) || global_tol < 0) {
		throw vina_runtime_error("Tether tolerance tol must be finite and >= 0.");
	}
	if (!std::isfinite(resolve_tol) || resolve_tol < 0) {
		throw vina_runtime_error("Tether resolve tolerance must be finite and >= 0.");
	}
	if (!std::isfinite(ambiguity_tol) || ambiguity_tol < 0) {
		throw vina_runtime_error("Tether ambiguity tolerance must be finite and >= 0.");
	}
	sz n = m_model.num_movable_atoms_for_tether();
	if (n == 0) {
		throw vina_runtime_error("Cannot resolve tether reference: model has no movable atoms.");
	}

	std::vector<int> claimed_by(n, -1);
	VINA_FOR_IN(r, refs) {
		const vec& p = refs[r].pos;
		// Resolve to the nearest movable ligand atom by INPUT coordinate,
		// tracking the second-nearest to detect ambiguity.
		double best = std::numeric_limits<double>::max();
		double second = std::numeric_limits<double>::max();
		sz best_i = 0;
		VINA_FOR(i, n) {
			double dist = (m_model.get_coords(i) - p).norm();
			if (dist < best) { second = best; best = dist; best_i = i; }
			else if (dist < second) { second = dist; }
		}

		if (best > resolve_tol) {
			std::ostringstream msg;
			msg.setf(std::ios::fixed, std::ios::floatfield);
			msg << std::setprecision(3)
			    << "Tether reference atom " << (r + 1) << " at (" << p[0] << ", " << p[1] << ", " << p[2]
			    << ") has no movable ligand atom within " << resolve_tol << " A (nearest is " << best << " A away).";
			throw vina_runtime_error(msg.str());
		}
		if (second - best < ambiguity_tol) {
			std::ostringstream msg;
			msg.setf(std::ios::fixed, std::ios::floatfield);
			msg << std::setprecision(3)
			    << "Tether reference atom " << (r + 1) << " at (" << p[0] << ", " << p[1] << ", " << p[2]
			    << ") is ambiguous: nearest movable atom is " << best << " A away, second-nearest "
			    << second << " A (within " << ambiguity_tol << " A of each other).";
			throw vina_runtime_error(msg.str());
		}
		if (claimed_by[best_i] >= 0) {
			std::ostringstream msg;
			msg << "Tether reference atom " << (r + 1) << " resolves to movable atom " << best_i
			    << ", which is already tethered by reference atom " << (claimed_by[best_i] + 1) << ".";
			throw vina_runtime_error(msg.str());
		}
		claimed_by[best_i] = (int)r;

		double tol = std::isnan(refs[r].tol) ? global_tol : refs[r].tol;
		// Reuse the existing add path: bounds check, provenance line, struct build.
		add_tether((int)best_i, p[0], p[1], p[2], k, tol);
	}

	if (m_verbosity > 0) {
		std::cout << "Tether reference resolved: " << refs.size() << " atom(s) tethered"
		          << " (k=" << k << ", default tol=" << global_tol << ")\n";
	}
}

void Vina::clear_tethers() {
	m_model.clear_tethers();
}

Vina::TetherRank Vina::parse_tether_rank(const std::string& name) {
	if (name == "clean") return TetherRank::clean;
	if (name == "penalized") return TetherRank::penalized;
	if (name == "filtered") return TetherRank::filtered;
	if (name == "deviation") return TetherRank::deviation;
	throw vina_runtime_error("Invalid --tether_rank '" + name +
	                         "'. Expected clean, penalized, filtered or deviation.");
}

static const char* tether_rank_name(Vina::TetherRank rank) {
	switch (rank) {
		case Vina::TetherRank::penalized: return "penalized";
		case Vina::TetherRank::filtered: return "filtered";
		case Vina::TetherRank::deviation: return "deviation";
		case Vina::TetherRank::clean: return "clean";
	}
	return "clean";
}

void Vina::tether_pose_metrics::add(const tether_deviation& d) {
	if (d.violation > 0) ++violations;
	normalized_violation += d.normalized_violation;
	penalty += d.penalty;
}

// The caller has already placed the model at pose.
Vina::tether_pose_metrics Vina::measure_tether_deviations(const conf& pose, std::ostream* remarks) const {
	tether_pose_metrics total;
	for (const auto& tether : m_model.tethers()) {
		const auto d = eval_position_tether_deviation(tether, m_model.get_coords(tether.atom));
		total.add(d);
		if (remarks)
			*remarks << std::setprecision(3)
			         << "REMARK TETHER DEV pos atom " << tether.atom << " d " << d.distance
			         << " tol " << tether.tol << " viol " << d.violation << '\n';
	}
	const fl rad_to_deg = 180.0 / pi;
	for (const auto& tether : m_model.dihedral_tethers()) {
		const auto d = eval_dihedral_tether_deviation(tether, pose.ligands[0].torsions[tether.torsion_index]);
		total.add(d.flat_bottom);
		if (remarks)
			*remarks << std::setprecision(2)
			         << "REMARK TETHER DEV dih tors " << tether.torsion_index
			         << " delta_deg " << d.delta * rad_to_deg << " tol_deg " << tether.tol * rad_to_deg
			         << " viol_deg " << d.flat_bottom.violation * rad_to_deg << '\n';
	}
	return total;
}

std::string Vina::tether_deviation_remarks(const conf& pose) const {
	if (!m_model.has_tethers() && !m_model.has_dihedral_tethers())
		return {};

	std::ostringstream remarks;
	remarks.imbue(std::locale::classic());
	remarks << std::fixed;
	const auto total = measure_tether_deviations(pose, &remarks);
	// kpos / kdih: penalty is defined on RADIANS for the angular term while the dih line
	// prints viol_deg, so without the force constants a consumer reading only the pdbqt
	// cannot recompute `penalty`. (claude objection I-2; SPEC section 2.)
	const double kpos = m_model.tethers().empty() ? 0.0 : m_model.tethers()[0].k;
	const double kdih = m_model.dihedral_tethers().empty() ? 0.0 : m_model.dihedral_tethers()[0].k;
	remarks << std::setprecision(4) << "REMARK TETHER DEV total npos " << m_model.tethers().size()
	        << " ndih " << m_model.dihedral_tethers().size() << " nviol " << total.violations
	        << " sumviol_norm " << total.normalized_violation << " penalty " << total.penalty
	        << " kpos " << std::setprecision(3) << kpos << " kdih " << kdih
	        << " rank_mode " << tether_rank_name(m_pose_tether_rank) << '\n';
	return remarks.str();
}

bool Vina::rank_tether_poses(output_container& poses) {
	if (m_pose_tether_rank == TetherRank::clean || poses.size() < 2
	    || (!m_model.has_tethers() && !m_model.has_dihedral_tethers()))
		return false;

	// Read each geometry just once. The last key preserves the clean order
	// when all the requested keys tie.
	using rank_key = std::tuple<fl, fl, fl, sz>;
	std::unordered_map<const output_type*, rank_key> keys;
	keys.reserve(poses.size());
	bool any_satisfied = false;
	bool any_violated = false;
	VINA_FOR_IN(i, poses) {
		const auto& pose = poses[i];
		const fl clean = not_max(pose.e) ? pose.e : max_fl;
		m_model.set(pose.c);
		const auto d = measure_tether_deviations(pose.c);
		any_satisfied |= d.violations == 0;
		any_violated |= d.violations != 0;
		switch (m_pose_tether_rank) {
			case TetherRank::penalized:
				keys.emplace(&pose, rank_key(clean + d.penalty, 0, 0, i));
				break;
			case TetherRank::filtered:
				keys.emplace(&pose, rank_key(d.violations != 0, 0, clean, i));
				break;
			case TetherRank::deviation:
				keys.emplace(&pose, rank_key(d.violations, d.normalized_violation, clean, i));
				break;
			case TetherRank::clean:
				break;
		}
	}
	if (m_pose_tether_rank == TetherRank::filtered && (!any_satisfied || !any_violated))
		return false;
	poses.sort([&keys](const output_type& a, const output_type& b) {
		return keys.at(&a) < keys.at(&b);
	});
	return true;
}

std::string Vina::tether_remarks() {
	// Provenance for the output pdbqt: one header line plus one line per atom.
	// Returns "" when nothing is tethered so untethered output stays byte-identical.
	if (!m_model.has_tethers())
		return std::string();

	const std::vector<tether_restraint>& ts = m_model.tethers();
	std::ostringstream r;
	r.setf(std::ios::fixed, std::ios::floatfield);
	r << "REMARK TETHER k=" << std::setprecision(3) << ts[0].k
	  << " tol=" << std::setprecision(3) << ts[0].tol
	  << " natoms=" << ts.size() << "\n";
	VINA_FOR_IN(i, ts) {
		const tether_restraint& t = ts[i];
		r << "REMARK TETHER atom " << t.atom
		  << " ref " << std::setprecision(3) << t.ref[0] << " " << t.ref[1] << " " << t.ref[2]
		  << " tol " << std::setprecision(3) << t.tol << "\n";
	}
	return r.str();
}

void Vina::add_dihedral_tether(int torsion_index, double ref, double k, double tol) {
	// Validate: ligand must be initialized so we know how many torsions exist.
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot add dihedral tether: ligand not initialized. Load the ligand first.");
	}
	// Validate: torsion index must be within the primary ligand's torsion range.
	sz n_tors = m_model.num_torsions_for_tether();
	if (torsion_index < 0 || (sz)torsion_index >= n_tors) {
		throw vina_runtime_error("Dihedral tether torsion index out of range (ligand has "
		                         + std::to_string(n_tors) + " torsions).");
	}
	if (!std::isfinite(k) || k < 0) {
		throw vina_runtime_error("Dihedral tether force constant k must be finite and >= 0.");
	}
	if (!std::isfinite(tol) || tol < 0 || tol > pi) {
		throw vina_runtime_error("Dihedral tether tolerance tol must be finite and in [0, pi] rad (0-180 deg); a wider flat bottom covers the whole circle and the restraint would never fire.");
	}
	const std::vector<dihedral_restraint>& existing = m_model.dihedral_tethers();
	VINA_FOR_IN(i, existing) {
		if (existing[i].torsion_index == (sz)torsion_index) {
			throw vina_runtime_error("Torsion " + std::to_string(torsion_index)
			                         + " already has a dihedral tether attached.");
		}
	}
	dihedral_restraint t;
	t.torsion_index = (sz)torsion_index;
	t.ref = ref;
	t.k = k;
	t.tol = tol;
	m_model.add_dihedral_tether(t);

	// Report so the user can verify the intended torsion. Angles echoed in degrees.
	if (m_verbosity > 0) {
		const double rad2deg = 180.0 / pi;
		std::cout << "Dihedral tether added: torsion " << torsion_index
		          << " tethered to reference " << (ref * rad2deg) << " deg"
		          << " with k=" << k << " kcal/mol/rad^2, tol=" << (tol * rad2deg) << " deg\n";
	}
}

void Vina::clear_dihedral_tethers() {
	m_model.clear_dihedral_tethers();
}

std::vector<dihedral_restraint> read_dihedral_tether_file(const std::string& filename,
                                                          double global_k, double global_tol_deg) {
	if (!std::isfinite(global_k) || global_k < 0) {
		throw std::runtime_error("Dihedral tether force constant k must be finite and >= 0.");
	}
	if (!std::isfinite(global_tol_deg) || global_tol_deg < 0 || global_tol_deg > 180.0) {
		throw std::runtime_error("Dihedral tether tolerance must be finite and in [0, 180] degrees.");
	}
	std::ifstream in(filename.c_str());
	if (!in) {
		throw std::runtime_error("Cannot open dihedral tether file: " + filename);
	}

	const double deg2rad = pi / 180.0;
	std::vector<dihedral_restraint> tethers;
	std::string line;
	int line_number = 0;

	while (std::getline(in, line)) {
		++line_number;

		std::string trimmed = boost::algorithm::trim_copy(line);
		if (trimmed.empty() || trimmed[0] == '#')
			continue; // skip blank lines and comments

		// Each data line is "torsion_index ref [tol]" with angles in DEGREES.
		// tol is optional; if omitted it falls back to global_tol_deg.
		std::istringstream ss(trimmed);
		int torsion_index;
		double ref_deg;
		if (!(ss >> torsion_index >> ref_deg)) {
			throw std::runtime_error("Malformed dihedral tether file line " + std::to_string(line_number)
			                         + " (expected 'torsion_index ref [tol]'): " + line);
		}
		if (torsion_index < 0) {
			throw std::runtime_error("Negative torsion_index on dihedral tether file line "
			                         + std::to_string(line_number) + ": " + line);
		}
		// Optional third field = per-line tol; if absent, fall back to the global tol.
		// (Read as a token first, because under C++11 a failed numeric extraction
		// would clobber the value to 0 rather than leave the default in place.)
		double tol_deg = global_tol_deg;
		std::string tok;
		if (ss >> tok) {
			try {
				size_t used = 0;
				tol_deg = std::stod(tok, &used);
				if (used != tok.size()) throw std::invalid_argument("trailing characters");
			} catch (const std::exception&) {
				throw std::runtime_error("Malformed tol on dihedral tether file line "
				                         + std::to_string(line_number) + ": " + line);
			}
			std::string extra;
			if (ss >> extra) {
				throw std::runtime_error("Too many fields on dihedral tether file line " + std::to_string(line_number)
				                         + " (expected at most 3: 'torsion_index ref [tol]'): " + line);
			}
		}
		if (!std::isfinite(tol_deg) || tol_deg < 0 || tol_deg > 180.0) {
			throw std::runtime_error("tol must be in [0, 180] degrees on dihedral tether file line "
			                         + std::to_string(line_number) + ": " + line);
		}

		dihedral_restraint t;
		t.torsion_index = (sz)torsion_index;
		t.ref = ref_deg * deg2rad;
		t.k = global_k;
		t.tol = tol_deg * deg2rad;
		tethers.push_back(t);
	}

	return tethers;
}

std::vector<tether_restraint> read_tether_file(const std::string& filename, double global_k) {
	if (!std::isfinite(global_k) || global_k < 0) {
		throw std::runtime_error("Tether force constant k must be finite and >= 0.");
	}
	std::ifstream in(filename.c_str());
	if (!in) {
		throw std::runtime_error("Cannot open tether file: " + filename);
	}

	std::vector<tether_restraint> tethers;
	std::string line;
	int line_number = 0;

	while (std::getline(in, line)) {
		++line_number;

		// Trim leading/trailing whitespace to reliably detect blank/comment lines.
		std::string trimmed = boost::algorithm::trim_copy(line);
		if (trimmed.empty() || trimmed[0] == '#')
			continue; // skip blank lines and comments

		// Each data line must have exactly 5 whitespace-separated fields.
		std::istringstream ss(trimmed);
		int atom;
		double x, y, z, tol;
		std::string extra;
		if (!(ss >> atom >> x >> y >> z >> tol)) {
			throw std::runtime_error("Malformed tether file line " + std::to_string(line_number)
			                         + " (expected 'atom x y z tol'): " + line);
		}
		if (ss >> extra) {
			throw std::runtime_error("Too many fields on tether file line " + std::to_string(line_number)
			                         + " (expected exactly 5: 'atom x y z tol'): " + line);
		}
		if (atom < 0) {
			throw std::runtime_error("Negative atom index on tether file line "
			                         + std::to_string(line_number) + ": " + line);
		}
		if (!std::isfinite(tol) || tol < 0) {
			throw std::runtime_error("Negative or non-finite tol on tether file line "
			                         + std::to_string(line_number) + ": " + line);
		}

		tether_restraint t;
		t.atom = (sz)atom;
		t.ref = vec(x, y, z);
		t.k = global_k;
		t.tol = tol;
		tethers.push_back(t);
	}

	return tethers;
}

std::vector<tether_reference_atom> read_tether_reference_file(const std::string& filename) {
	std::ifstream in(filename.c_str());
	if (!in) {
		throw std::runtime_error("Cannot open tether reference file: " + filename);
	}

	// Read every line up front so we can auto-detect the format.
	std::vector<std::string> lines;
	std::string line;
	while (std::getline(in, line))
		lines.push_back(line);

	// PDB/PDBQT mode if the extension says so, or if any line begins with
	// ATOM/HETATM. Otherwise parse as a plain "x y z [tol]" coordinate list.
	bool pdb_mode = false;
	std::string lower = boost::algorithm::to_lower_copy(filename);
	if (boost::algorithm::ends_with(lower, ".pdb") || boost::algorithm::ends_with(lower, ".pdbqt"))
		pdb_mode = true;
	if (!pdb_mode) {
		VINA_FOR_IN(i, lines) {
			std::string t = boost::algorithm::trim_left_copy(lines[i]);
			if (boost::algorithm::starts_with(t, "ATOM") || boost::algorithm::starts_with(t, "HETATM")) {
				pdb_mode = true;
				break;
			}
		}
	}

	const double NA = std::numeric_limits<double>::quiet_NaN();
	std::vector<tether_reference_atom> refs;
	int line_number = 0;

	VINA_FOR_IN(i, lines) {
		++line_number;
		const std::string& raw = lines[i];

		if (pdb_mode) {
			// Take each ATOM/HETATM record's coordinate from fixed PDB columns
			// 31-54 (0-indexed substrings 30..38, 38..46, 46..54).
			if (!(boost::algorithm::starts_with(raw, "ATOM") || boost::algorithm::starts_with(raw, "HETATM")))
				continue;
			if (raw.size() < 54)
				throw std::runtime_error("Truncated ATOM/HETATM record on tether reference file line "
				                         + std::to_string(line_number) + ": " + raw);
			try {
				double x = std::stod(raw.substr(30, 8));
				double y = std::stod(raw.substr(38, 8));
				double z = std::stod(raw.substr(46, 8));
				tether_reference_atom a;
				a.pos = vec(x, y, z);
				a.tol = NA; // no per-atom tol in a PDB record; use the global default
				refs.push_back(a);
			} catch (const std::exception&) {
				throw std::runtime_error("Malformed coordinates on tether reference file line "
				                         + std::to_string(line_number) + ": " + raw);
			}
		} else {
			std::string trimmed = boost::algorithm::trim_copy(raw);
			if (trimmed.empty() || trimmed[0] == '#')
				continue; // skip blank lines and comments

			std::istringstream ss(trimmed);
			double x, y, z;
			if (!(ss >> x >> y >> z)) {
				throw std::runtime_error("Malformed tether reference file line " + std::to_string(line_number)
				                         + " (expected 'x y z [tol]'): " + raw);
			}
			// Optional fourth field = per-atom tol. Read as a token first so a
			// failed numeric extraction doesn't clobber the NaN sentinel.
			double tol = NA;
			std::string tok;
			if (ss >> tok) {
				try {
					size_t used = 0;
					tol = std::stod(tok, &used);
					if (used != tok.size()) throw std::invalid_argument("trailing characters");
				} catch (const std::exception&) {
					throw std::runtime_error("Malformed tol on tether reference file line "
					                         + std::to_string(line_number) + ": " + raw);
				}
				std::string extra;
				if (ss >> extra)
					throw std::runtime_error("Too many fields on tether reference file line " + std::to_string(line_number)
					                         + " (expected at most 4: 'x y z [tol]'): " + raw);
				if (!std::isfinite(tol) || tol < 0)
					throw std::runtime_error("Negative or non-finite tol on tether reference file line "
					                         + std::to_string(line_number) + ": " + raw);
			}
			tether_reference_atom a;
			a.pos = vec(x, y, z);
			a.tol = tol;
			refs.push_back(a);
		}
	}

	if (refs.empty())
		throw std::runtime_error("No reference atoms found in tether reference file: " + filename);

	return refs;
}

std::vector<double> Vina::optimize(output_type& out, int max_steps) {
	// Local optimization of the ligand conf
	change g(m_model.get_size());
	quasi_newton quasi_newton_par;
	const fl slope = 1e6;
	const vec authentic_v(1000, 1000, 1000);
	std::vector<double> energies_before_opt;
	std::vector<double> energies_after_opt;
	int evalcount = 0;

	// Define the number minimization steps based on the number moving atoms
	if (max_steps == 0) {
		max_steps = unsigned((25 + m_model.num_movable_atoms()) / 3);
		if (m_verbosity > 1)
			std::cout << "Number of local optimization steps: " << max_steps << "\n";
	}
	quasi_newton_par.max_steps = max_steps;

	if (m_verbosity > 1) {
		std::cout << "Before local optimization:\n";
		energies_before_opt = score();
		show_score(energies_before_opt);
	}

	doing("Performing local search", m_verbosity, 0);
	// Try 5 five times to optimize locally the conformation
	VINA_FOR(p, 5) {
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			quasi_newton_par(m_model, m_precalculated_byatom, m_grid,    out, g, authentic_v, evalcount);
			// Break if we succeed to bring (back) the ligand within the grid
			if (m_grid.is_in_grid(m_model))
				break;
		} else {
			quasi_newton_par(m_model, m_precalculated_byatom, m_ad4grid, out, g, authentic_v, evalcount);
			if (m_ad4grid.is_in_grid(m_model))
				break;
		}
	}
	done(m_verbosity, 0);

	energies_after_opt = score();

	return energies_after_opt;
}

std::vector<double> Vina::optimize(int max_steps) {
	// Local optimization of the ligand conf
	// Check if ff, box and ligand were initialized
	// Check if the ligand is not outside the box
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do the optimization. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do the optimization. Affinity maps were not initialized.");
	} else if (!m_grid.is_in_grid(m_model)) {
		throw vina_runtime_error("The ligand is outside the grid box. Increase the size of the grid box or center it accordingly around the ligand.");
	}

	double e = 0;
	conf c;

	if (!m_poses.empty()) {
		// if m_poses is not empty, it means that we did a docking before
		// But it is really that useful to minimize after docking?
		e = m_poses[0].e;
		c = m_poses[0].c;
	} else {
		c = m_model.get_initial_conf();
	}

	output_type out(c, e);

	std::vector<double> energies = optimize(out, max_steps);

	return energies;
}

output_container Vina::remove_redundant(const output_container &in, fl min_rmsd) {
	output_container tmp;
	VINA_FOR_IN(i, in)
	add_to_output_container(tmp, in[i], min_rmsd, in.size());
	return tmp;
}

void Vina::global_search(const int exhaustiveness, const int n_poses, const double min_rmsd, const int max_evals) {
	// Vina search (Monte-carlo and local optimization)
	// Check if ff, box and ligand were initialized
	if (!m_ligand_initialized) {
		throw vina_runtime_error("Cannot do the global search. Ligand(s) was(ere) not initialized.");
	} else if (!m_map_initialized) {
		throw vina_runtime_error("Cannot do the global search. Affinity maps were not initialized.");
	} else if (exhaustiveness < 1) {
		throw vina_runtime_error("Exhaustiveness must be 1 or greater");
	}

	if (exhaustiveness < m_cpu) {
		std::cerr << "WARNING: At low exhaustiveness, it may be impossible to utilize all CPUs.\n";
	}

	double e = 0;
	double intramolecular_energy = 0;
	const vec authentic_v(1000, 1000, 1000);
	model best_model;
	boost::optional<model> ref;
	output_container poses;
	m_pose_tether_rank = m_tether_rank;
	m_tether_order_applied = false;
	std::stringstream sstm;
	rng generator(static_cast<rng::result_type>(m_seed));

	// Setup Monte-Carlo search
	parallel_mc parallelmc;
	sz heuristic = m_model.num_movable_atoms() + 10 * m_model.get_size().num_degrees_of_freedom();
	parallelmc.mc.global_steps = unsigned(70 * 3 * (50 + heuristic) / 2); // 2 * 70 -> 8 * 20 // FIXME
	parallelmc.mc.local_steps = unsigned((25 + m_model.num_movable_atoms()) / 3);
	parallelmc.mc.max_evals = max_evals;
	parallelmc.mc.min_rmsd = min_rmsd;
	parallelmc.mc.num_saved_mins = n_poses;
	parallelmc.mc.hunt_cap = vec(10, 10, 10);
	parallelmc.num_tasks = exhaustiveness;
	parallelmc.num_threads = m_cpu;
	parallelmc.display_progress = (m_verbosity > 0);

	// Docking search
	sstm << "Performing docking (random seed: " << m_seed << ")";
	doing(sstm.str(), m_verbosity, 0);
	if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
		parallelmc(m_model, poses, m_precalculated_byatom,    m_grid, m_grid.corner1(), m_grid.corner2(), generator, m_progress_callback);
	} else {
		parallelmc(m_model, poses, m_precalculated_byatom, m_ad4grid, m_ad4grid.corner1(), m_ad4grid.corner2(), generator, m_progress_callback);
	}
	done(m_verbosity, 1);

	// Docking post-processing and rescoring
	poses = remove_redundant(poses, min_rmsd);

	if (!poses.empty()) {
		// For the Vina scoring function, we take the intramolecular energy from the best pose
		// the order must not change because of non-decreasing g (see paper), but we'll re-sort in case g is non strictly increasing
		if (m_sf_choice == SF_VINA || m_sf_choice == SF_VINARDO) {
			// Refine poses if no_refine is false and got receptor
			if (!m_no_refine & m_receptor_initialized) {
				change g(m_model.get_size());
				quasi_newton quasi_newton_par;
				//std::vector<double> energies_before_opt;
				//std::vector<double> energies_after_opt;
				int evalcount = 0;
				const fl slope = 1e6;
				m_non_cache.slope = slope;
				quasi_newton_par.max_steps = unsigned((25 + m_model.num_movable_atoms()) / 3);

				VINA_FOR_IN(i, poses){
					VINA_FOR(p, 5){
						m_non_cache.slope = 100 * std::pow(10.0, 2.0*p);
						quasi_newton_par(m_model, m_precalculated_byatom, m_non_cache, poses[i], g, authentic_v, evalcount);
						if(m_non_cache.within(m_model))
							break;
					}
					poses[i].coords = m_model.get_heavy_atom_movable_coords();
					m_non_cache.slope = slope;
					// rescoring in case a ligand or flex sidechain atom is outside box
					// ensuring poses will be sorted with the same slope (a.k.a. out of
					// box penalty) that will be used to calculate final energies.
					m_model.set(poses[i].c);
					double all_grids = m_non_cache.eval(m_model, authentic_v[1]);
					double inter_pairs = m_model.eval_inter(m_precalculated_byatom, authentic_v); // ligand -- flex
					double intra_pairs = m_model.evalo(m_precalculated_byatom, authentic_v); // flex_i -- flex_i and flex_i -- flex_j
					double lig_intra = m_model.evali(m_precalculated_byatom, authentic_v); // ligand_i -- ligand_i
					poses[i].e = all_grids + inter_pairs + intra_pairs + lig_intra;
				}
			} else if (m_model.has_tethers() || m_model.has_dihedral_tethers()) {
				// The surviving poses were selected using the restrained search objective.
				// Use a common unbound-energy offset (zero) to rank them by the
				// reported objective before taking the best pose's intramolecular energy.
				VINA_FOR_IN(i, poses) {
					m_model.set(poses[i].c);
					poses[i].e = score(0)[0];
				}
			}

			poses.sort(); // clean energy after refinement or tethered grid rescoring
			m_model.set(poses[0].c);
			if (m_no_refine || !m_receptor_initialized)
				intramolecular_energy = m_model.eval_intramolecular(m_precalculated_byatom, m_grid, authentic_v);
			else
				intramolecular_energy = m_model.eval_intramolecular(m_precalculated_byatom, m_non_cache, authentic_v);
		}

		VINA_FOR_IN(i, poses) {
			if (m_verbosity > 1)
				std::cout << "ENERGY FROM SEARCH: " << poses[i].e << "\n";

			m_model.set(poses[i].c);

			// For AD42 intramolecular_energy is equal to 0
			std::vector<double> energies = score(intramolecular_energy);
			// Store energy components in current pose
			poses[i].e = energies[0]; // specific to each scoring function
			poses[i].inter = energies[1] + energies[2];
			poses[i].intra = energies[3] + energies[4] + energies[5];
			poses[i].total = poses[i].inter + poses[i].intra; // cost function for optimization
			poses[i].conf_independent = energies[6]; // "torsion"
			poses[i].unbound = energies[7]; // specific to each scoring function

			if (m_verbosity > 1) {
				std::cout << "FINAL ENERGY: \n";
				show_score(energies);
			}
		}

		// In AD4, the unbound energy is intra for each pose, so order may have changed
		// The order does not change in Vina because unbound is intra of the 1st pose
		if (m_sf_choice == SF_AD42)
			poses.sort();

		// Keep the clean best pose as the energy reference in every mode.
		// Other ranks only permute poses after their reported scores are final.
		m_tether_order_applied = rank_tether_poses(poses);

		// Now compute RMSD from the best model
		// Necessary to do it in two pass for AD4 scoring function
		m_model.set(poses[0].c);
		best_model = m_model;

		if (m_verbosity > 0) {
			std::cout << '\n';
			std::cout << "mode |   affinity | dist from best mode\n";
			std::cout << "     | (kcal/mol) | rmsd l.b.| rmsd u.b.\n";
			std::cout << "-----+------------+----------+----------\n";
		}

		VINA_FOR_IN(i, poses) {
			m_model.set(poses[i].c);

			// Get RMSD between current pose and best_model
			const model &r = ref ? ref.get() : best_model;
			poses[i].lb = m_model.rmsd_lower_bound(r);
			poses[i].ub = m_model.rmsd_upper_bound(r);

			if (m_verbosity > 0) {
				std::cout << std::setw(4) << i + 1 << "    " << std::setw(9) << std::setprecision(4) << poses[i].e;
				std::cout << "  " << std::setw(9) << std::setprecision(4) << poses[i].lb;
				std::cout << "  " << std::setw(9) << std::setprecision(4) << poses[i].ub << "\n";
			}
		}

		// Clean up by putting back the best pose in model
		m_model.set(poses[0].c);
	} else {
		std::cerr << "WARNING: Zero poses in output container after global search. This should not be happening and is likely a bug.\n";
		std::cerr << "WARNING: If possible, please file a bug report with your input files and random seed on GitHub.\n";
	}

	// Store results in Vina object
	m_poses = poses;
}

Vina::~Vina() {
	//OpenBabel::OBMol m_mol;
	// model and poses
	model m_receptor;
	model m_model;
	output_container m_poses;
	bool m_receptor_initialized;
	bool m_ligand_initialized;
	// scoring function
	scoring_function_choice m_sf_choice;
	flv m_weights;
	precalculate_byatom m_precalculated_byatom;
	precalculate m_precalculated_sf;
	// maps
	cache m_grid;
	ad4cache m_ad4grid;
	non_cache m_non_cache;
	bool m_map_initialized;
	// global search
	int m_cpu;
	int m_seed;
	// others
	int m_verbosity;
}
