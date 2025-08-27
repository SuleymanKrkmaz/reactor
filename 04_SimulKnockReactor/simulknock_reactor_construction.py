#**********************************************************************************
# Copyright (c) 2025 Process Systems Engineering (AVT.SVT), RWTH Aachen University
#
# This program and the accompanying materials are made available under the
# terms of the Eclipse Public License 2.0 which is available at
# http://www.eclipse.org/legal/epl-2.0.
#
# SPDX-License-Identifier: EPL-2.0
#
# The source code can be found here:
# https://git.rwth-aachen.de/avt-svt/public/SimulKnock
#
#*********************************************************************************

'''
@file: simulknock_reactor_construction
@author: Anita Lisa Ziegler, Marc-Daniel Stumm, Tim Prömper, Clemens Kortmann, Luis Schrade, Ilias Ouzlim, Alexander Mitsos
@description: File responsible for constructing the optimization problem for the simultaneous microbial strain and bioreactor optimization.
Done by reading the necessary network parameters from csv files during the preprocessing, then constructing optimization problem from smaller blocks such as the constraints associated with the metabolic network, the knockouts etc.
NOTE: The variable simulknock_optimization_problem.Substrate_feed is the substrate concentration in the feed in g/L; The feed rate has to be limited by an upper bound artificially, as it will be at the upper bound anyways. For a different substrate concentration in the feed, the upper bound has to be adapted by the user.
'''
import util.read_metabolic_network_parameters as csv_parameter_reader
import math
import pandas as pd
import pyomo.environ as pe
from gurobipy import *


def construct_simulknock(network_name, target_chemical, substrate_name, numbering_up, heat, max_amount_STR, kinetic_type, num_knockouts, production_capacity, network_reduction, parameters):
    # Function for constructing the simultaneous strain and process optimization problem
    #Inputs:
    # 1) network_name :Name of metabolic network of interest
    # currently supports:
    # - "e_coli_core": E.coli core network(DOI: 10.1128/ecosalplus.10.2.1 )
    # - "iML1515": at the time of writing this file, the most extensive E.coli MG1655 metabolic network available (PMID: 29020004)
    # 2) target_chemical: name of target chemical of interest in form of reaction id (e.g., EX_ac_e for acetate in iML1515)
    # 3) substrate: name of substrate (C-source) supplied to the medium. Currently all other C-sources are then set to be 0 // The substrate used is glucose. Alternative substrates are also possible, the price has to be adjusted accordingly.
    # 4) kinetic_type: choice between "Michaelis-Menten" and "monod" in SimulKnock. "monod" is recommended in SimulKnockReactor, due to computing time and pH-model
    # 5) num_knockouts: the maximum number of knockouts
    # 6) network_reduction: Note that by default, the metabolic network during preprocessing uses network reduction in the form of graph clustering to improve convergence.
    # SimulKnockReactor inputs:
    # 7) production_capacity: yearly production capacity of the process, has to be met by SimulKnockReactor
    # 8) t_annual: yearly working hours to achieve capacity
    # 9) t_amortization: number of years over which investment cost is distributed
    # Output:
    # simulknock: pyomo Concretemodel: optimization problem maximizing the space time yield of the target chemical under mass balance constraints for the process quantities, with an embedded metabolic network level being reformulated to a single-level problem through strong duality


    # add '/' to network_name to access folder
    network_name = "../Preprocessing/output/"+network_name + "/"
    csv_parameter_reader.print_metabolic_network_information(network_name)
    # Read all matrices from csv files
    # Input: string containing the folder where the csv files are; Output: matrices for the optimization problem
    [S, B, Q, S_trans, Q_trans] = csv_parameter_reader.preprocessing_metabolic_network_matrix_parameters(network_name)
    # Read all vectors from csv files
    # Input: string containing the folder where the csv files are; Output: vectors for the optimization problem
    [b, c_bio, c_obj, c_glc, ub, lb, d] = csv_parameter_reader.preprocessing_metabolic_network_vector_parameters(network_name)
    # Read all sets from csv files
    # Input: string containing the folder where the csv files are; Output: sets for optimization problem concerning the nonzero entries in the matrices
    [row_list_of_nonzero_columns_S, row_list_of_nonzero_columns_S_trans, row_list_of_nonzero_columns_Q,
        row_list_of_nonzero_columns_B] = csv_parameter_reader.preprocessing_metabolic_network_set_parameters(network_name)
    # Read all sets concerning knockouts from csv files
    # Input: string containing the folder where the csv files are; Output: sets for optimization problem concerning knockouts
    [set_reactions_not_to_target, set_blocked_reactions,
        set_possible_knockouts] = csv_parameter_reader.preprocessing_knockout_set_parameters(network_name)
    # Read all important indices from csv files
    # Input: string containing the folder where the csv files are; Output: indices of biomass reaction, the target chemical and the glucose and oxygen reaction
    # additional metabolites can be defined in definition of preprocessing_metabolic_network_indices_parameters()- function in read_metabolic_network_parameters.py
    [idx_bm_forward, idx_glc_backwards, idx_substrate_uptake, idx_o2_backwards, idx_target_chem_forward, idx_he_forward, idx_he_backwards, idx_ammonia_forward] = csv_parameter_reader.preprocessing_metabolic_network_indices_parameters(network_name,target_chemical,substrate_name)
    #, idx_ac_forward, idx_ac_backwards, idx_akg_forward, idx_akg_backwards, idx_co2_forward, idx_co2_backwards, idx_for_forward, idx_for_backwards, idx_fum_forward, idx_fum_backwards, idx_gln_forward, idx_gln_backwards, idx_glu_forward, idx_glu_backwards, idx_lac_forward, idx_lac_backwards, idx_mal_forward, idx_mal_backwards, idx_nh4_forward, idx_nh4_backwards, idx_pi_forward, idx_pi_backwards, idx_pyr_forward, idx_pyr_backwards, idx_succ_forward, idx_succ_backwards] = csv_parameter_reader.preprocessing_metabolic_network_indices_parameters(network_name,target_chemical,substrate_name)
    # Read the cardinalities of important sets
    # Input: string containing the folder where the csv files are; Output: important cardinalities for the different sets
    [num_metabolites, num_reactions_ori, num_reactions_irrev,
        num_add_constr] = csv_parameter_reader.preprocessing_metabolic_cardinality_parameters(network_name)
    
    if network_reduction:
        # Import sections from preprocessing, denoting linear paths throughout the metabolic network without any branches
        sections = csv_parameter_reader.preprocessing_sections(network_name)    # Import sections from preprocessing, denoting linear paths throughout the metabolic network without any branches

    # Read molecular weight
    # Get table of all molecular weights from Excel file
    DF_M_w = pd.read_excel(io="../Preprocessing/output/Molecular weights/molecular_weights.xlsx", sheet_name="Molecular weights exchange meta", usecols="A:C", index_col=1)
    # Remove 'EX_' and '_reverse' from substrate name
    M_substrate = DF_M_w.loc[substrate_name[3:-8], 'Molecular weight[g/mmol]']  #g/mmol
    M_o2 = DF_M_w.loc['o2_e', 'Molecular weight[g/mmol]']   #g/mmol
    # Remove 'EX_' from target chemical name
    M_target_chem = DF_M_w.loc[target_chemical[3:], 'Molecular weight[g/mmol]']

    # change upper bound from glucose uptake to new substrate
    ub[idx_substrate_uptake] =ub[idx_glc_backwards]
    # Catch case that glucose stays substrate, if not set glucose uptake to zero
    if idx_substrate_uptake != idx_glc_backwards:
        ub[idx_glc_backwards]=0
    # Set parameters to correctly switch between the two possible kinetics
    #NOTE in SimulKnockReactor, we use monod kinetics. Michaelis-Menten is not compatible with pH-calculations.
    #if kinetic_type=="Michaelis-Menten":
    #    # Source for MM parameters: (Meadows et al., 2010, 10.1016/j.ymben.2009.07.006)
    #    K_S = parameters['K_S_MM_glc']['Value']  # mmol/L
    #    v_glc_max = parameters['v_glc_max']['Value']  # mmol/gCDW/h
    #    v_kin_max = v_glc_max
    #    c_kin = c_glc
    #    v_bm_max = parameters['v_bio_opt']['Value']  # 1/h
    #    # Ensure that correct uptake bound is set
    #    # NOTE: This may cause optimization problem to become infeasible depending on the amount of glucose available during the FBA.
    #    # Setting f to 0 should solve this issue
    #    ub[idx_substrate_uptake]=v_glc_max
    if kinetic_type=="monod":
        # Parameters taken from Wick et al. 2008( https://doi.org/10.1046/j.1462-2920.2001.00231.x)
        # Use parameters from continuous reactor
        K_S = parameters['K_S_Monod']['Value']  # g/L
        v_bm_max = parameters['v_bio_opt']['Value']  # 1/h
        v_kin_max = v_bm_max
        c_kin = c_bio


    # 1.3 Create pyomo sets
    # Create model
    simulknock_optimization_problem = pe.ConcreteModel()
    # Create set containing all metabolites
    simulknock_optimization_problem.set_metabolites = pe.Set(initialize=range(num_metabolites))
    # Create set of all reactions in metabolic networks, contains both reversible and irreversible reactions
    simulknock_optimization_problem.set_reactions_ori = pe.Set(initialize=range(num_reactions_ori))
    # Create second set of reactions, this time with all reversible reactions replaced by two irreversible reactions
    simulknock_optimization_problem.set_reactions_irrev = pe.Set(initialize=range(num_reactions_irrev))
    # Create set of possible knockouts
    simulknock_optimization_problem.set_possible_knockouts = pe.Set(initialize=set_possible_knockouts)
    # Create set containing all additional linear constraints
    # Unless otherwise specified, contains 2 constraints:
    # v[biomass]>=f*v[biomass][Wild type], which imposes that at least a fraction f of the wild type growth rate
    # is achieved at the optimal solution -- left out due to being obsolete
    # v[ATPM]>= MAINTENANCE, the non growth associated maintenance (MAINTENANCE) must be supplied, else the cell dies
    simulknock_optimization_problem.set_add_constr = pe.Set(initialize=range(num_add_constr))

    if network_reduction:
        # Create set containing all sections
        simulknock_optimization_problem.set_number_of_sections = pe.Set(initialize=range(len(sections)))
        # Create sets for each section length
        def rule_sections(problem, k):
            return range(len(sections[k]))
        simulknock_optimization_problem.set_number_of_reactions_in_sections = pe.Set(simulknock_optimization_problem.set_number_of_sections, initialize=rule_sections)
        # Link each section to the number of reactions in the section. E.g., for section with index zero containing three reactions, create (0,0),(0,1),(0,2)
        # Allows for easy implementation of linking constraint (see link_within_section)
        def link_between(problem):
            return ((k,v) for k in problem.set_number_of_sections for v in problem.set_number_of_reactions_in_sections[k])
        simulknock_optimization_problem.sections = pe.Set(dimen=2, initialize=link_between)
    # 1.4 Definitions of optimization variables
    # 1.4.1 Process level variables
    # binary variables for reaction knockout (y=0) or inclusion (y=1)
    simulknock_optimization_problem.y = pe.Var(simulknock_optimization_problem.set_reactions_ori, within=pe.Binary)
    # Process level variables
    upper_bound_process_var = 200
    simulknock_optimization_problem.P = pe.Var(bounds=(0, 250))  # Target chemical concentration in g/L  
    simulknock_optimization_problem.X = pe.Var(bounds=(0, upper_bound_process_var))  # biomass concentration in g_(Cell Dry Weight)/L
    simulknock_optimization_problem.Substrate_feed = pe.Var(bounds=(1, 100)) # Substrate concentration in feed in g/L
    # feed rate doesn't have to be limited artificially with min cost | set to 50 due to substrate inhibition in E coli according to van Heerden 2013
    if kinetic_type == "Michaelis-Menten":
        simulknock_optimization_problem.Substrate = pe.Var(bounds=(0, 50))  # Substrate concentration in reactor in g/L; for Monod, no extra variable needed for substrate concentration  
    # concentration within reactor can't be larger than feed concentration due to continuous flow through reactor

    # define variable of the space-time yield and the fluxes of substrate, product and oxygen that are returned in the postprocessing routine
    simulknock_optimization_problem.flux_substrate = pe.Var(bounds=(-1*(1e+3), 1e+3))                    # [mmol/g_CDW/h]
    simulknock_optimization_problem.flux_product = pe.Var(bounds=(-1*(1e+3), 1e+3))                      # [mmol/g_CDW/h]
    simulknock_optimization_problem.flux_oxygen = pe.Var(bounds=(-1*(1e+3), 1e+3))                       # [mmol/g_CDW/h]
    simulknock_optimization_problem.flux_biomass = pe.Var(bounds=(-1*(1e+3), 1e+3))                      # [1/h]
    
    # aux variables are used for reformulating equations which are not linear or quadratic, also the ones used in Gurobi approximation constraints in main file are named "aux"
    # except for _aux_proton_balance, which is the H+ concentration, they dont serve an analytical purpose
    #
    # Size calculation and aeration variables
    simulknock_optimization_problem.power_input = pe.Var(bounds=(0, 100))                # Stirring Power input [kW]
    simulknock_optimization_problem.power_compressor = pe.Var(bounds=(0, 500))              # Compressor Power input [kW]

    # Oxygen supply variables
    simulknock_optimization_problem.OUR_molar = pe.Var(bounds=(0, 250))                     # volume flow of air/oxygen consumed by culture [mmol/L/h]
    simulknock_optimization_problem.sup_velocity = pe.Var(bounds=(0.0001, 10))              # [m/s]
    simulknock_optimization_problem.sup_velocity_aux = pe.Var(bounds=(0.1, 3))              # helper variable for Gen Constraint in main
    simulknock_optimization_problem.STR_kla = pe.Var(bounds=(0, 10))                        # [1/s]
    simulknock_optimization_problem.STR_kla_aux = pe.Var(bounds=(0.5, 6))                  # helper variable for Gen Constraint in main
    simulknock_optimization_problem.spec_power = pe.Var(bounds=(0.500, 10))                # specific power input for Van't Riet Eq. [kW/m3]
    simulknock_optimization_problem.reactor_outflow = pe.Var(bounds=(0, 500))               # [m3\h]

    if production_capacity >= 10000:
        simulknock_optimization_problem.volume_flow_oxygen = pe.Var(bounds=(0, 1000))       # [m3/h] V_dot_O2
        simulknock_optimization_problem.volume_flow_air = pe.Var(bounds=(0, 5000))          # [m3/h] V_dot_O2 / 0.21 = V_dot_air
    else:
        simulknock_optimization_problem.volume_flow_oxygen = pe.Var(bounds=(0, 100))        # [m3/h] V_dot_O2
        simulknock_optimization_problem.volume_flow_air = pe.Var(bounds=(0, 500))           # [m3/h] V_dot_O2 / 0.21 = V_dot_air

    # Compute dimensions of reactor and culture volumes, as well as volume of gas holdup in dependence of the yearly production capacity
    if production_capacity >= 10000:
        simulknock_optimization_problem.reactor_diameter = pe.Var(bounds=(0, 100))               # [m] 
        simulknock_optimization_problem.reactor_crossSec = pe.Var(bounds=(0, 100))               # [m2]    
        max_volume_reactor = 100                                                                 # [m3]
        simulknock_optimization_problem.volume_reactor = pe.Var(bounds=(0, 100))                 # [m3]
        simulknock_optimization_problem.volume_culture = pe.Var(bounds=(0, 100))                 # [m3] // volume of the actual culture of the broth in the reactor
        simulknock_optimization_problem.volume_gas = pe.Var(bounds=(0,100))                      # [m3] // volume of the disperse aerated gas in the reactor
    else: 
        simulknock_optimization_problem.reactor_diameter = pe.Var(bounds=(0, 10))               # [m] 
        simulknock_optimization_problem.reactor_crossSec = pe.Var(bounds=(0, 10))               # [m2]    
        max_volume_reactor = parameters['V_upper_R']['Value']                                   # [m3]
        simulknock_optimization_problem.volume_reactor = pe.Var(bounds=(0, 10))                 # [m3]
        simulknock_optimization_problem.volume_culture = pe.Var(bounds=(0, 10))                 # [m3] // volume of the actual culture of the broth in the reactor
        simulknock_optimization_problem.volume_gas = pe.Var(bounds=(0,10))                      # [m3] // volume of the disperse aerated gas in the reactor
    
    simulknock_optimization_problem.height_culture_gas = pe.Var(bounds=(0, 30))             # [m] // height of the culture and gas holdup
    simulknock_optimization_problem.height_culture = pe.Var(bounds=(0, 25))                 # [m] // height of the culture

    if numbering_up == True:
        max_vol_combined = max_amount_STR * max_volume_reactor
        simulknock_optimization_problem.reactor_outflow_combined = pe.Var(bounds=(0, max_vol_combined))                     # [m3/h]
        simulknock_optimization_problem.reactor_amount = pe.Var(bounds=(1, max_amount_STR), within=pe.PositiveIntegers)     # [-] 

    # auxiliary variables for computation of air cost
    #simulknock_optimization_problem.cost_of_air_aux_1 = pe.Var(bounds=(-1*(1e+3), 1e+3))          # helper variable for computation of air cost
    #simulknock_optimization_problem.cost_of_air_aux_2 = pe.Var(bounds=(-1*(1e+3), 1e+3))          # helper variable for computation of air cost
    #simulknock_optimization_problem.cost_air_single_aux = pe.Var(bounds=(-1*(1e+3), 1e+3))        # helper variable for computation of air cost
    
    # define variable epsilon_gas and corresponding auxiliary variables for computations with the gas hold-up 
    simulknock_optimization_problem.eps_gas = pe.Var(bounds=(0, 0.3))                       # [-]
    simulknock_optimization_problem.sup_velocity_eps_aux = pe.Var(bounds=(0.001, 4.5))      # helper variable for computations with the gas hold-up  
    simulknock_optimization_problem.spec_power_aux = pe.Var(bounds=(0.8, 2))               # helper variable for computations with the gas hold-up

    # Cooling variables
    simulknock_optimization_problem.met_heat_gen = pe.Var(bounds=(0, 100))               # metabolic heat generation [kW]
    simulknock_optimization_problem.heat = pe.Var(bounds=(0, 100))                       # total heat (metabolic + stirring) [kW]
    simulknock_optimization_problem.cooling_agent_flow = pe.Var(bounds=(0, 1000))           # flowrate of the cooling agent [kg/h]
    simulknock_optimization_problem.power_pump = pe.Var(bounds=(0, 100))                 # cooling pump power input [kW]
    #simulknock_optimization_problem.cooling_area = pe.Var(bounds=(0, 150))                  # cooling area, upper bound based on the maximum of the diameter and limited by the cross section [m2]
    if heat == 'thermo':
        simulknock_optimization_problem._aux_heat_squared_term = pe.Var(bounds=(0, 1000))       # aux variable for heating
    
    # pH Calculation Variables
    # variable bounds are computed from parameters for pH
    simulknock_optimization_problem.pH = pe.Var(bounds=(parameters['pH_lower_bound']['Value'], parameters['pH_upper_bound']['Value']))                                          # [-]
    simulknock_optimization_problem.pH_negative = pe.Var(bounds=(-1 * parameters['pH_upper_bound']['Value']+3, -1 * parameters['pH_lower_bound']['Value']+3)) # +3 due to calculation being in mmol/L instead of mol/L                       # helper variable for Gen Constraint in main
    simulknock_optimization_problem.proton_balance_strong = pe.Var(bounds=(0, 5000))                                                                                              # balance for all strong pH influences
    # simulknock_optimization_problem.proton_balance_weak = pe.Var()                                                                                                            # not generally recommended, except for very large amounts of weak acids/bases
    simulknock_optimization_problem._aux_proton_balance = pe.Var(bounds=(10**(-1 * parameters['pH_upper_bound']['Value'])*10**3, 10**(-1 * parameters['pH_lower_bound']['Value'])*10**3))   # H+ concentration [mmol/L], used in Gen constraint for pH, combines strong and weak proton balance
    simulknock_optimization_problem.growth_inhibition = pe.Var(bounds=(0.1, 1))                                                                                                 # [-]

    sqr_lower = (parameters['pH_upper_bound']['Value'] - parameters['CPM_lower_pH']['Value']) * (parameters['pH_lower_bound']['Value'] - parameters['CPM_upper_pH']['Value'])
    sqr_upper = (parameters['pH_lower_bound']['Value'] - parameters['CPM_lower_pH']['Value']) * (parameters['pH_upper_bound']['Value'] - parameters['CPM_upper_pH']['Value'])
    simulknock_optimization_problem._aux_inhib_squared_term = pe.Var(bounds=(sqr_lower, sqr_upper))                                                                             # CPM helper variable
    sqr2_upper = max(
        (parameters['pH_lower_bound']['Value'] - parameters['CPM_optimum_pH']['Value'])**2, (parameters['pH_upper_bound']['Value'] - parameters['CPM_optimum_pH']['Value'])**2
        )
    simulknock_optimization_problem._aux_inhib_squared_term2 = pe.Var(bounds=(0, sqr2_upper))                                                                                 # CPM helper variable

    

    # Concentrations of pH-relevant components, in [mol/L]
    # can have negative values since flux_out - flux_in of strain is balanced. Negative values indicate that the component would be supplied by the broth (currently not modeled)
    # include these and H+_equivalent counterparts when weak pH calculation is desired
    #
    # simulknock_optimization_problem.c_acetate = pe.Var(bounds=(-1, 5))
    # simulknock_optimization_problem.c_oxogluterate = pe.Var(bounds=( -1, 5))
    #simulknock_optimization_problem.c_co2 = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.c_formate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.c_fumarate = pe.Var(bounds=( -1, 5))
    #simulknock_optimization_problem.c_glutamine = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.c_glutamate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.c_lactate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.c_malate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.c_ammonium = pe.Var()
    # simulknock_optimization_problem.c_phosphate = pe.Var()
    # simulknock_optimization_problem.c_pyruvate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.c_succinate = pe.Var(bounds=( -1, 5))
    simulknock_optimization_problem.c_pH_control_acid = pe.Var(bounds=(0, 5000), initialize = 0)       # Degree of freedom [mmol/L]
    simulknock_optimization_problem.c_pH_control_base = pe.Var(bounds=(0, 5000))                      # Degree of freedom [mmol/L]

    # H+ equivalents of weak components for charge balance, in [mol/L], see description of concentrations
    #
    # simulknock_optimization_problem.eq_acetate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_oxogluterate = pe.Var(bounds=( -1, 5))
    #simulknock_optimization_problem.eq_co2 = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_formate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_fumarate = pe.Var(bounds=( -1, 5))
    #simulknock_optimization_problem.eq_glutamine = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_glutamate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_lactate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_malate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_ammonium = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_phosphate = pe.Var(bounds=( -1, 5)) 
    # simulknock_optimization_problem.eq_pyruvate = pe.Var(bounds=( -1, 5))
    # simulknock_optimization_problem.eq_succinate = pe.Var(bounds=( -1, 5))

    # Cost variables
    if production_capacity >= 10000:
        simulknock_optimization_problem.cost_STR = pe.Var(bounds=(0, 1300))                # [kUSD]        
        simulknock_optimization_problem.aux_cost_STR = pe.Var(bounds=(0, 30))              # helper variable to compute cost of reactor
        simulknock_optimization_problem.aux_volume_STR = pe.Var(bounds=(0, 250))           # helper variable to compute cost of reactor
    else:
        simulknock_optimization_problem.cost_STR = pe.Var(bounds=(0, 1300))                # [kUSD]        
        simulknock_optimization_problem.aux_cost_STR = pe.Var(bounds=(0, 10))              # helper variable to compute cost of reactor
        simulknock_optimization_problem.aux_volume_STR = pe.Var(bounds=(0, 25))            # helper variable to compute cost of reactor
        
    
    simulknock_optimization_problem.cost_compressor = pe.Var(bounds=(0, 2000))             # [kUSD]
    simulknock_optimization_problem.aux_cost_compressor = pe.Var(bounds=(0, 170))          # helper variable to compute cost of compressor

    #if numbering_up == True:
    #        simulknock_optimization_problem.cost_air_single = pe.Var(bounds=(0, 100))      # [USD/h]
    #simulknock_optimization_problem.cost_air = pe.Var(bounds=(0, 100))                     # [USD/h]


    # Auxiliary variables for rational term in kinetics
    #if kinetic_type == "Michaelis-Menten":
    #    simulknock_optimization_problem.rational_term = pe.Var(bounds=(0, 1))
    if kinetic_type == "monod":
	# The upper bound is calculated by inserting the feed concentration into the Monod equation, which yields an upper bound on possible growth rate. Inserting this upper bound on the growth rate into the calculations gives the upper bound for the rational term of the substrate.
        simulknock_optimization_problem.rational_term_substrate = pe.Var(bounds=(0, 2300))


    # 1.4.2 Metabolic network variables
    # 1.4.2.1 primal variables
    # reaction fluxes( problem is formulated so that fluxes are always positive)
    simulknock_optimization_problem.v = pe.Var(simulknock_optimization_problem.set_reactions_irrev, bounds=(0, 1000))
    # 1.4.2.2 Dual variables
    # dual variables:
    # upper bound
    upper_bound_duals_lambda = 10000
    upper_bound_duals_mu_lb = 10000
    upper_bound_duals_mu_ub = 10000
    upper_bound_duals_add_constr = 10000
    upper_bound_duals_kinetics = 10000
    # dual variables for equality constraint S*v=b, split to ensure positive bounds
    simulknock_optimization_problem.lambda_1 = pe.Var(simulknock_optimization_problem.set_metabolites,
                                      bounds=(-1 * upper_bound_duals_lambda, upper_bound_duals_lambda))
    # simulknock_optimization_problem.lambda_2 = pe.Var(simulknock_optimization_problem.set_metabolites, bounds=(0, upper_bound_duals_lambda))
    # dual variables for inequalities (upper and lower bounds, additional linear ineq constraints)
    simulknock_optimization_problem.mu_ub = pe.Var(simulknock_optimization_problem.set_reactions_irrev, bounds=(0, upper_bound_duals_mu_ub))
    simulknock_optimization_problem.mu_lb = pe.Var(simulknock_optimization_problem.set_reactions_irrev, bounds=(0, upper_bound_duals_mu_lb))
    simulknock_optimization_problem.mu_add_constr = pe.Var(simulknock_optimization_problem.set_add_constr, bounds=(0, upper_bound_duals_add_constr))
    simulknock_optimization_problem.mu_kinetics = pe.Var(bounds=(0, upper_bound_duals_kinetics))

    # 2 Constraints
    # 2.1 Process level constraints:
    # 2.1.1 Constraints in following order:
    #       Substrate mass balance
    #       Cooling
    #       Size/O2 calculation and O2 mass balance
    #       Calculation of reactor CAPEX
    #       Strong/weak pH balance
    #       Growth inhibition model (CPM)
    #       Target chem mass balance
    #       auxiliary constraints for Knockouts


    # Mass balance biomass in reactor will be left out, instead dilution rate is replaced by cell growth rate
    # def mass_balance_biomass(problem):
    #    return (problem.v[idx_bm_forward]-problem.D)*problem.X == 0
    # simulknock_optimization_problem.mass_balance_biomass = pe.Constraint(rule=mass_balance_biomass)

    # Mass balance substrate for process level
    #if kinetic_type == "Michaelis-Menten":
    #    def mass_balance_substrate(problem):
    #        # dilution rate is replaced by cell growth rate
    #        return -problem.v[idx_substrate_uptake] * M_substrate * problem.X + problem.v[idx_bm_forward] * (problem.Substrate_feed - problem.Substrate) == 0 # [mmol/g_CDW/h] * [g/mmol] * [g_CDW/L] + [1/h] * ([g/L] - [g/L]) = [-]
    if kinetic_type == "monod":
        def mass_balance_substrate(problem):
            # dilution rate is replaced by cell growth rate
            # -v_s * M_s * c_bio + v_bio * (c_s_feed - K_s * rational_term_substrate) = 0, with rational_term_substrate = v'_bio / (v_max_bio - v'_bio)
            return -problem.v[idx_substrate_uptake] * M_substrate * problem.X + problem.v[idx_bm_forward] * (problem.Substrate_feed - K_S * problem.rational_term_substrate) == 0 # [mmol/g_CDW/h] * [g/mmol] * [g_CDW/L] + [1/h] * ([g/L] - [g/L]*[-]) = [-]

        # Probably need to impose limit on substrate, else will cause problems due to organism eating too much
        def limit_substrate(problem):
            return K_S * problem.rational_term_substrate <= problem.Substrate_feed # [g/L] * [-] <= [g/L]

        simulknock_optimization_problem.limit_substrate = pe.Constraint(rule=limit_substrate)

    simulknock_optimization_problem.mass_balance_substrate = pe.Constraint(rule=mass_balance_substrate)

    # Constraints to output the space-time yield and the fluxes of substrate, product and oxygen that are returned in the postprocessing routine
    def flux_substrate_constraint(problem):
        return problem.flux_substrate == problem.v[idx_glc_backwards] # [mmol/g_CDW/h] = [mmol/g_CDW/h]
    simulknock_optimization_problem.flux_substrate_constraint = pe.Constraint(rule=flux_substrate_constraint)

    def flux_product_constraint(problem):
        return problem.flux_product == problem.v[idx_target_chem_forward] # [mmol/g_CDW/h] = [mmol/g_CDW/h]
    simulknock_optimization_problem.flux_product_constraint = pe.Constraint(rule=flux_product_constraint)

    def flux_oxygen_constraint(problem):
        return problem.flux_oxygen == problem.v[idx_o2_backwards] # [mmol/g_CDW/h] = [mmol/g_CDW/h]
    simulknock_optimization_problem.flux_oxygen_constraint = pe.Constraint(rule=flux_oxygen_constraint)

    def flux_biomass_constraint(problem):
        return problem.flux_biomass == problem.v[idx_bm_forward] # [1/h] = [1/h]
    simulknock_optimization_problem.flux_biomass_constraint = pe.Constraint(rule=flux_biomass_constraint)

    # Cooling

    #def cooling_water_pump_constraint(problem):
        # Calculation of pump power according to Knoll et al.
        # P_pump = Q_dot_bio/(cp * delta T * efficiency * density_water) * pressure loss 
        # P_pump = J/(s * J/kg/K * K * kg/m^3) * N/m^2 = Nm/s = J/s
        # Q_dot_bio = OUR * V_reac * correlation parameter
        # Q_dot_bio = mmol/L/h * m^3 * 1000 L/m^3 * kWh/mol = W =J/s
        #return problem.power_pump == 1/3600 * (problem.OUR_molar * problem.volume_reactor * 1000 * parameters['cor_OUR_heat']['Value'])/(parameters['heatcapacity_water']['Value'] * 10 * parameters['efficiency']['Value'] * parameters['density_water']['Value']) * parameters['pressure_loss']['Value']

    #simulknock_optimization_problem.cooling_water_pump_constraint = pe.Constraint(rule=cooling_water_pump_constraint)

    if heat == 'correlation':
        def met_heat_gen_constraint(problem):
            # Q_dot_met = correlation parameter * OUR * V_broth [W]
            return problem.met_heat_gen == parameters['cor_OUR_heat']['Value'] * problem.OUR_molar * problem.volume_culture # [kW] = [kWh/mol] * [mmol/L/h] * [m3]
        
        simulknock_optimization_problem.met_heat_gen_constraint = pe.Constraint(rule=met_heat_gen_constraint)
        
    elif heat == 'thermo':
        # split up in 2 constraints, since Gurobi can only go up to second order
        def _aux_heat_gen_squared_term(problem):
            return problem._aux_heat_squared_term == problem.X * problem.volume_culture  # [g_CDW] = [g_CDW/L] * [m3] Note that conversion from L to m3 occurs in met_heat_gen_constraint below
            
        simulknock_optimization_problem._aux_heat_gen_squared_term = pe.Constraint(rule=_aux_heat_gen_squared_term)

        def met_heat_gen_constraint(problem):
            #Q_dot_met = biomass_concentration * Volume * sum(combustion heat)
            return problem.met_heat_gen == problem._aux_heat_squared_term * 1000 * 1/3600 * 1/1000 * (- parameters['heat_c_substrate']['Value'] * problem.v[idx_substrate_uptake] - parameters['heat_c_ammonia']['Value'] * problem.v[idx_ammonia_forward] + parameters['heat_c_formate']['Value'] * problem.v[idx_target_chem_forward] + parameters['heat_c_biomass']['Value'] * problem.v[idx_bm_forward])
            # [kW] = [g_CDW/L] * [m^3] * [L/m^3] * [h/s] * kJ/J ([J/mmol] * [mmol/(g_CDW * h)])
        simulknock_optimization_problem.met_heat_gen_constraint = pe.Constraint(rule=met_heat_gen_constraint)

    def heat_constraint(problem):
        # Q_dot = Q_dot_met + Q_dot_stir [W]
            return problem.heat == problem.met_heat_gen + problem.power_input # [kW] = [kW] + [kW]
    
    simulknock_optimization_problem.heat_constraint = pe.Constraint(rule=heat_constraint)

    def cooling_agent_constraint(problem):
        # m_dot_cool = Q_dot/(cp * delta T) [kg/h]
        return problem.cooling_agent_flow == 3600 * problem.heat / (parameters['heatcapacity_water']['Value'] * parameters['delta_T']['Value']) # [kg/h] = [s/h] * [kW] / ( [kJ/kg/K] * [K])
    
    simulknock_optimization_problem.cooling_agent_constraint = pe.Constraint(rule=cooling_agent_constraint)

    def height_culture_gas_constraint(problem):
        # H_culture + H_gas = (V_culture + V_gas) / A_cross
        return problem.height_culture_gas * problem.reactor_crossSec == (problem.volume_culture + problem.volume_gas) # [m] * [m2] = [m3] + [m3]
    
    simulknock_optimization_problem.height_constraint = pe.Constraint(rule=height_culture_gas_constraint)

    def cooling_water_pump_constraint(problem):
        # P_pump = (m_dot_cool * g * H)/pump_efficiency [kW]
        return problem.power_pump == (1 / 3600) * (problem.cooling_agent_flow * problem.height_culture_gas * parameters['gravity']['Value']) / parameters['pump_efficiency']['Value'] # [kW] = [h/s] * ([kg/h] * [m] * [-] * [m/s2]) / [-]
    simulknock_optimization_problem.cooling_water_pump_constraint = pe.Constraint(rule=cooling_water_pump_constraint)

    # Cooling Area needed
    #

    # def cooling_area_constraint(problem):
    #     # A_cool >= Q_dot / (conductivity * (T - T_mean)) [m^2]
    #         return problem.cooling_area >= problem.heat * 1000 / ((parameters['temperature_culture']['Value'] - parameters['T_mean']['Value']) * parameters['thermal_conductivity']['Value'])
    
    # simulknock_optimization_problem.cooling_area_constraint = pe.Constraint(rule=cooling_area_constraint)

    # def cooling_diameter_height_constraint(problem):
    #     # A_cool >= pi * (D^2 / 4) + pi * D * H = pi * (D^2 / 4) + pi * D^2 * height_to_width [m^2]
    #         return problem.cooling_area == math.pi * (problem.reactor_diameter ** 2) / 4 + math.pi * (problem.reactor_diameter ** 2) * parameters['culture_height_to_width']['Value']
    
    # simulknock_optimization_problem.cooling_diameter_height_constraint = pe.Constraint(rule=cooling_diameter_height_constraint)

    # Size calculations
    if numbering_up == True:
        def outflow_constraint(problem):
            hourly_production = production_capacity / parameters['t_annual']['Value'] # [kg/h] = [kg/a] / [h/a]
            # hourly_volume_flow_combined * target chemical concentration = hourly_product_flow
            # P = [g/L] = [kg/m3], units are ok
            return problem.reactor_outflow_combined * problem.P == hourly_production # [m3/h] * [g/L] = [kg/h]
    
        simulknock_optimization_problem.outflow_constraint = pe.Constraint(rule=outflow_constraint)

        def amount_constraint(problem):
            # hourly_volume_flow_combined = hourly_volume_flow * n_R
            return problem.reactor_outflow_combined == problem.reactor_outflow * problem.reactor_amount # [m3/h] = [m3/h] * [-]

        simulknock_optimization_problem.amount_constraint = pe.Constraint(rule=amount_constraint)
    else:
        def outflow_constraint(problem):
            hourly_production = production_capacity / parameters['t_annual']['Value'] # [kg/h] = [kg/a] / [h/a] 
            # hourly_volume_flow * target chemical concentration = hourly_product_flow
            # P = [g/L] = [kg/m3], units are ok
            return problem.reactor_outflow * problem.P == hourly_production # [m3/h] * [g/L] = [kg/h]
    
        simulknock_optimization_problem.outflow_constraint = pe.Constraint(rule=outflow_constraint)



    def production_constraint(problem):
        # Volume_culture = reactor_outflow / growth_rate
        return problem.volume_culture * problem.v[idx_bm_forward] == problem.reactor_outflow  # [m3] * [1/h] = [m3/h]

    simulknock_optimization_problem.production_constraint = pe.Constraint(rule=production_constraint)

    
    # use calculated volume for crossection and diameter
    def crossSec_constraint(problem):
        # Reactor_crossection = pi * Reactor_diameter^2 /4
        return problem.reactor_crossSec == math.pi * (problem.reactor_diameter ** 2) / 4 # [m2] = [-] * [m2]
    
    simulknock_optimization_problem.crossSec_constraint = pe.Constraint(rule=crossSec_constraint)

    def height_culture_constraint(problem):
        # height_culture = q * reactor_diameter
        return problem.height_culture == parameters['culture_height_to_width']['Value'] * problem.reactor_diameter # [m] = [-] * [m] 
    
    simulknock_optimization_problem.height_culture_constraint =  pe.Constraint(rule=height_culture_constraint)

    def volume_constraint(problem):
        # volume_culture = Reactor_crossection * height_culture
        return problem.volume_culture == problem.reactor_crossSec * problem.height_culture # [m3] = [m2] * [m]
    
    simulknock_optimization_problem.volume_constraint =  pe.Constraint(rule=volume_constraint)

    # for reactor vessel CAPEX

    def volume_reactor_constraint(problem):
        # reactor volume equals sum of volume of culture and gas, multiplied by headspace parameter
        # Volume_reactor = beta * (Volume_culture + Volume_gas)
        return problem.volume_reactor == parameters['headspace_multiplier']['Value'] * (problem.volume_culture + problem.volume_gas) # [m3] = [-] * ([m3] + [m3])
    
    simulknock_optimization_problem.volume_reactor_constraint =  pe.Constraint(rule=volume_reactor_constraint)
    
    # Cost_STR = USD 40000 * (volume reactor/ 0.5 m3)^0.6
    def _aux_volume_constraint(problem):
        # 0.5 is minimum size of V_r, which is a parameter to the cost equation, retrieved from Powell et al. 2008
        # headspace multiplier increases reactor volume paid for to account for headspace over broth
        # base volume is volume in m3 associated with base reactor cost
        # aux_volume_STR = Volume_reactor / Volume_reactor_ref
        return problem.aux_volume_STR == problem.volume_reactor / parameters['volume_reference']['Value'] # [-] = [-] * [m/m]
    
    simulknock_optimization_problem._aux_volume_constraint =  pe.Constraint(rule=_aux_volume_constraint)

    def _aux_CAPEX_constraint(problem):
        # base_cost_reactor is minimum cost of base_volume reactor, which is a parameter to the cost equation, retrieved from Powell et al. 2008
        # Cost_STR /(t_annual * t_amortization) = Cost_STR_Ref * (aux_volume_STR) ^ (0.6) / (t_annual * t_amortization) = Cost_STR_Ref * (Volume_reactor / Volume_reactor_ref) ^ (0.6) / (t_annual * t_amortization)
        # Equation is multiplied by factor 1/1000 to reformulate from [USD] to [kUSD]
        return problem.cost_STR == 1/1000 * problem.aux_cost_STR *(parameters['base_cost_reactor']['Value']) # [kUSD] = [kUSD/USD] * [USD]
    
    simulknock_optimization_problem._aux_CAPEX_constraint =  pe.Constraint(rule=_aux_CAPEX_constraint)

    def _aux_CAPEX_lb_constraint(problem):
        # optional constraint to declare minimum reactor cost
        return problem.cost_STR >= 1/1000 * problem.aux_cost_STR *(parameters['base_cost_reactor']['Value']) # [kUSD] >= [kUSD/USD] * [USD]
    
    # simulknock_optimization_problem._aux_CAPEX_lb_constraint =  pe.Constraint(rule=_aux_CAPEX_lb_constraint)

    # superficial velocity + auxiliary equation
    def OUR_constraint(problem):
        # OUR_molar = v_O2 * c_bio
        return problem.OUR_molar == problem.v[idx_o2_backwards] * problem.X  # [mmol/L/h] = [mmol/g_CDW/h] * [g_CDW/L]
    
    simulknock_optimization_problem.OUR_constraint =  pe.Constraint(rule=OUR_constraint)

    def volume_flow_oxygen_constraint(problem):
        # V_dot_oxygen = OUR_molar * M_oxygen * V_culture / density_oxygen
        return problem.volume_flow_oxygen == problem.OUR_molar * M_o2 * problem.volume_culture / parameters['density_oxygen']['Value'] # [m3/h] = [mmol/L/h] * [g/mmol] * [m3] * [m3/kg]
    
    simulknock_optimization_problem.volume_flow_oxygen_constraint =  pe.Constraint(rule=volume_flow_oxygen_constraint)

    def volume_flow_air_constraint(problem):
        # V_dot_air = V_dot_oxygen / 0.21
        return problem.volume_flow_air == problem.volume_flow_oxygen / 0.21 # [m3/h] = [m3/h] * [-]
    
    simulknock_optimization_problem.volume_flow_air_constraint =  pe.Constraint(rule=volume_flow_air_constraint)

    def velocity_constraint(problem):
        # Equation is multiplied by factor 1/3600 to reformulate it from [m/h] to [m/s]
        # u_s = V_dot_air / A_cross
        return problem.sup_velocity * problem.reactor_crossSec == problem.volume_flow_air / 3600 # [m/s] = [m3/h] * [1/m2] * [h/s]

    simulknock_optimization_problem.velocity_constraint =  pe.Constraint(rule=velocity_constraint)

    def _aux_spec_power_constraint(problem):
        # specific_power = P_agitation / Volume_culture
        return  problem.spec_power * problem.volume_culture == problem.power_input # [kW/m3] * [m3] = [kW]
    
    simulknock_optimization_problem.aux_spec_power_constraint =  pe.Constraint(rule=_aux_spec_power_constraint)

    def kla_constraint(problem):
        # kla equation constraints: kla = 0.002 * (P/V_R)^0.7 * (OUR*2.5 d/ rho_O2)^0.2
        # Calculation of superficial gas velocity and kla according to Humbird et al
        # k_La in 1/s, Power in kW, V in m3, sup velocity in m/s
        # k_La = 0.002 * kla_aux * sup_velocity_aux = 0.002 * (P_agitation / volume_culture) ^ (0.7) * u_s ^ (0.2)
        return  problem.STR_kla == 0.002 * problem.STR_kla_aux * 1e3**0.7 * problem.sup_velocity_aux # empirical equation, can be found in: Van't Riet K. Review of Measuring Methods and Results in Nonviscous Gas-Liquid Mass Transfer in Stirred Vessels. Industrial & Engineering Chemistry Process Design and Development
    
    simulknock_optimization_problem.kla_constraint =  pe.Constraint(rule=kla_constraint)

    # calculation of parameter epsilon that relates the disperse gas in the reactor to the volume of the culture and the reauired power for aeration
    # correlation of eps_gas can be found in: Wei�gaerber H. Begasen von Fluessigkeiten in Ruehrmaschinen. PhD thesis; 1976.    
    def gas_holdup_1_constraint(problem):
        # epsilon = 1.12 * (P_agitation / V_culture / density_culture) ^ (0.29) * (u_s) ^ (0.6)
        # empirical equation, can be found in: Wei�gaerber H. Begasen von Fluessigkeiten in Ruehrmaschinen. PhD thesis; 1976.  
        return parameters['density_culture']['Value']**(0.29) * problem.eps_gas == 1.12 * problem.spec_power_aux * 1e3**0.29 * problem.sup_velocity_eps_aux # [kg/m3]^0.29 * [-] = 1.12 * [kW/m3]^0.29 * W/kW ^0.29 * [m/s]^0.6
     
    simulknock_optimization_problem.gas_holdup_1_constraint =  pe.Constraint(rule=gas_holdup_1_constraint)

    def gas_holdup_2_constraint(problem):
        # epsilon = V_gas / (V_gas + V_culture)
        return (problem.volume_gas + problem.volume_culture) * problem.eps_gas == problem.volume_gas # ([m3] + [m3]) * [-] = [m3]

    simulknock_optimization_problem.gas_holdup_2_constraint =  pe.Constraint(rule=gas_holdup_2_constraint)

    # Compressor Power/Cost and Cost for air

    def compressor_power_constraint(problem):
        # Calculation of Compressor power use according to Luyben / Ulonska
        # power of compressor is output in [kW], since it is needed in this type of unit for the subsequent computation of the compressor cost
        # Equation is multiplied by factor 1/1000 to reformulate from [W] to [kW], by factor 100000 to reformulate from [bar] to [Pa] and by factor 1/3600 to reformulate from [1/h] to [1/s] 
        # P_compressor = p_0 * V_dot_air * 1 / eta_compress * (alpha / (alpha - 1)) * ((p_air / p_0) ^ ((alpha - 1) / alpha) - 1)
        return problem.power_compressor == 1e-3 * 1e+5 * 1/3600 * parameters['p_0']['Value'] * problem.volume_flow_air * 1 / parameters['compress_efficiency']['Value'] * parameters['polytropic_coefficient']['Value']/(parameters['polytropic_coefficient']['Value']-1) * ((parameters['p_air']['Value'] / parameters['p_0']['Value'])**((parameters['polytropic_coefficient']['Value']-1)/parameters['polytropic_coefficient']['Value'])-1)
        # [kW] = [kW/W] * [Pa/bar] * [h/s] * [bar] * [m3/h] / [-] * [-] * ([-] - [-])
    
    simulknock_optimization_problem.compressor_power_constraint =  pe.Constraint(rule=compressor_power_constraint)

    def CAPEX_compressor_constraint(problem):
        # aux_cost_compressor is computed with general constraint, due to the exponent
        # Douglas correlation for compressor cost
        # [USD/h]: the factor 1/(parameters['t_annual']['Value']*parameters['t_amortization']['Value']) was added to ensure the unit [USD/h] instead of [USD] only
        # Equation is multiplied by factor 1/1000 to reformulate from [USD] to [kUSD]
        return problem.cost_compressor == 1/1000 * 5840 * problem.aux_cost_compressor # empirical equation, can be found in: W. L. Luyben Capital cost of compressors for conceptual design. Department of Chemical Engineering, Lehigh University, Bethlehem, PA, 18015, United States
    simulknock_optimization_problem.CAPEX_compressor_constraint =  pe.Constraint(rule=CAPEX_compressor_constraint)

    '''if numbering_up == True:
        # Function to compute the cost of air is divided in to 4 constraints to make it solvable by Gurobi. 
        # The function to compute the cost of air can be found in: Cardoso VM, Campani G, Santos MP, Silva GG, Pires MC, Gon�calves VM, et al. Cost analysis based on bioreactor cultivation conditions: Production of a soluble recombinant protein using Escherichia coli BL21(DE3). Biotechnology reports (Amsterdam, Netherlands) 2020;
        
        def cost_of_air_constraint_1(problem):
            # first helper constraint
            # Equation is multiplied by factor 1000 to reformulate from [m3] to [L]
            return problem.cost_of_air_aux_1 == 1000 * problem.volume_culture * problem.X # [g_CDW] = [L/m3] * [m3] * [g_CDW/L]
        
        simulknock_optimization_problem.cost_of_air_constraint_1 =  pe.Constraint(rule=cost_of_air_constraint_1)

        def cost_of_air(problem):
            # actual function computed in the mentioned literature by Cardoso VM, Campani G, Santos MP, Silva GG, Pires MC, Gon�calves VM, et al.
            return problem.cost_air_single_aux * problem.cost_of_air_aux_1 == (parameters['price_air']['Value'] * problem.volume_culture * problem.OUR_molar * M_o2 / parameters['density_oxygen']['Value']) * parameters['t_amortization']['Value'] * parameters['t_annual']['Value']
            # [USD/g_CDW] * [g_CDW] = ([USD/m3] * [m3] * [mmol/L/h] * [g/mmol] * [m3/kg] + [USD/Wh] * [W/kW] * [kW]) * [a] * [h/a]
            # units?
        simulknock_optimization_problem.cost_of_air =  pe.Constraint(rule=cost_of_air)

        def cost_of_air_constraint_2(problem):
            # second helper constraint: used to derive an expression of [g_CDW/h], which is then used as a factor to the actual function from the literature [USD/g_CDW], to obtain [USD/h]
            # Equation is multiplied by factor 1000 to reformulate from [m3] to [L]
            return problem.cost_of_air_aux_2 == problem.X * (1e+3) * problem.reactor_outflow # [g_CDW/h] = [g_CDW/L] * [L/m3] * [m3/h]
        
        simulknock_optimization_problem.cost_of_air_constraint_2 =  pe.Constraint(rule=cost_of_air_constraint_2)
        
        def cost_of_air_constraint_3(problem):
            # third helper constraint: multiplication of the function of the literature and the second helper constraint
            #return problem.cost_air_single == problem.cost_air_single_aux * problem.cost_of_air_aux_2 # [USD/h] = [USD/g_CDW] * [g_CDW/h]
            return problem.cost_air_single == problem.reactor_outflow * problem.OUR_molar * M_o2 / parameters['density_oxygen']['Value'] * parameters['price_air']['Value'] * parameters['t_amortization']['Value'] * parameters['t_annual']['Value']
        
        simulknock_optimization_problem.cost_of_air_constraint_3 =  pe.Constraint(rule=cost_of_air_constraint_3)

        def cost_of_air_combined(problem):
            # multiply cost of air for single reactor with reactor amount
            return problem.cost_air == problem.cost_air_single * problem.reactor_amount # [USD/h] = [USD/h] * [-]
        
        simulknock_optimization_problem.cost_of_air_combined =  pe.Constraint(rule=cost_of_air_combined)

    else:
        def cost_of_air_constraint_1(problem):
            # first helper constraint
            # Equation is multiplied by factor 1000 to reformulate from [m3] to [L]
            return problem.cost_of_air_aux_1 == (1e+3) * problem.volume_culture * problem.X # [g_CDW] = [L/m3] * [m3] * [g_CDW/L]
        
        simulknock_optimization_problem.cost_of_air_constraint_1 =  pe.Constraint(rule=cost_of_air_constraint_1)

        def cost_of_air(problem):
            # actual function computed in the mentioned literature by Cardoso VM, Campani G, Santos MP, Silva GG, Pires MC, Gon�calves VM, et al.
            return problem.cost_air_single_aux * problem.cost_of_air_aux_1 == (parameters['price_air']['Value'] * problem.volume_culture * problem.OUR_molar * M_o2 / parameters['density_oxygen']['Value'] + parameters['price_power']['Value'] * (1e+3) * problem.power_compressor) * parameters['t_amortization']['Value'] * parameters['t_annual']['Value']
            # [USD/g_CDW] * [g_CDW] = ([USD/m3] * [m3] * [mmol/L/h] * [g/mmol] * [m3/kg] + [USD/Wh] * [W/kW] * [kW]) * [a] * [h/a]
        simulknock_optimization_problem.cost_of_air =  pe.Constraint(rule=cost_of_air)

        def cost_of_air_constraint_2(problem):
            # second helper constraint: used to derive an expression of [g_CDW/h], which is then used as a factor to the actual function from the literature [USD/g_CDW], to obtain [USD/h]
            # Equation is multiplied by factor 1000 to reformulate from [m3] to [L]
            return problem.cost_of_air_aux_2 == problem.X * (1e+3) * problem.reactor_outflow # [g_CDW/h] = [g_CDW/L] * [L/m3] * [m3/h]
        
        simulknock_optimization_problem.cost_of_air_constraint_2 =  pe.Constraint(rule=cost_of_air_constraint_2)
        
        def cost_of_air_constraint_3(problem):
            # third helper constraint: multiplication of the function of the literature and the second helper constraint
            #return problem.cost_air == problem.cost_air_single_aux * problem.cost_of_air_aux_2 # [USD/h] = [USD/g_CDW] * [g_CDW/h]
            return problem.cost_air == problem.reactor_outflow * problem.OUR_molar * M_o2 / parameters['density_oxygen']['Value'] * parameters['price_air']['Value'] * parameters['t_amortization']['Value'] * parameters['t_annual']['Value']

        simulknock_optimization_problem.cost_of_air_constraint_3 =  pe.Constraint(rule=cost_of_air_constraint_3)'''


    # Mass balance oxygen for process level
    #
    # v_O2 * M_O2 * X = kla *(c_O2,f - c_O2)    |   OUR = OTR
    def mass_balance_oxygen(problem):
        # problem.oxygen is left out since it is ~0 when assuming aerobic fermentation, supported by Humbird et al | requires ideal mixing   
        # v_O2 * M_O2 * c_bio + k_La * (1 - 0.3) * c_O2_equil = 0 
        return -problem.v[idx_o2_backwards] * M_o2 * problem.X + (3600 * problem.STR_kla * (1 - parameters['phi']['Value']) * parameters['conc_equil_O2']['Value']) == 0 # [mmol/g_CDW/h] * [g/mmol] * [g_CDW/L] + ([h/s] * [1/s] * [-] * [g/L]) = [-]
    
    simulknock_optimization_problem.mass_balance_oxygen = pe.Constraint(rule=mass_balance_oxygen)
    
    
    # pH calculation with H+ Ion concentration
    #
    # forward is screted by microorganism, backwards is consumed, hence the sign change.
    def charge_balance_strong(problem):
        # c_strong,pH = c_i,strong,forward - c_i,strong,backwards
        # since [v]=[mmol/g_cdw*h], X and bm_forward are needed to convert to [mol/L], which is required for pH calculation

        return problem.proton_balance_strong  * problem.v[idx_bm_forward] == (problem.v[idx_he_forward] - problem.v[idx_he_backwards])  * problem.X # [mmol/L] *  [1/h] = [mmol/g_CDW/h] * [g_CDW/L]

    simulknock_optimization_problem.charge_balance_strong = pe.Constraint(rule=charge_balance_strong)

    # WEAK pH species constraint pairs:
    #
    # 1. converting units of chemicals in weak charge balance, neccessary since unit of K_a/K_b is mol/L
    # 2. calculating equivalent H+ concentration based on weak acid formula, seperatly done to acommodate squr term
    # Kb values for conjugate bases via Kw = Ka * Kb, Kw being 1*10^-14
    
    # def convert_unit_acetate(problem):
    #         return problem.c_acetate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_ac_forward] - problem.v[idx_ac_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_acetate = pe.Constraint(rule=convert_unit_acetate)
    # def H_eq_acetate(problem):
    #         K_a_acetate = 1.75388e-5     # from https://en.wikipedia.org/wiki/Acetic_acid
    #         K_b_acetate = 5.7016e-10
    #         return (problem.eq_acetate)**2 == problem.c_acetate * K_b_acetate
    # simulknock_optimization_problem.H_eq_acetate = pe.Constraint(rule=H_eq_acetate)
  
    # def convert_unit_akg(problem):
    #         return problem.c_oxogluterate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_akg_forward] - problem.v[idx_akg_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_akg = pe.Constraint(rule=convert_unit_akg)
    # def H_eq_oxogluterate(problem):
    #         # output metabolite is 2-oxoglutarate(2-), see chemical formula
    #         K_a_oxogluterate = 2.1878e-3    # from http://pseudomonas.umaryland.edu/PAMDB?MetID=PAMDB000623
    #         K_b_oxogluterate = 4.57e-12
    #         return problem.eq_oxogluterate **2 == problem.c_oxogluterate * K_b_oxogluterate
    # simulknock_optimization_problem.H_eq_oxogluterate = pe.Constraint(rule=H_eq_oxogluterate)
 
    #def convert_unit_co2(problem):
    #        return problem.c_co2 *1000 *problem.v[idx_bm_forward] == (problem.v[idx_co2_forward] - problem.v[idx_co2_backwards]) * problem.X
    #simulknock_optimization_problem.convert_unit_co2 = pe.Constraint(rule=convert_unit_co2)
    #def H_eq_co2(problem):
    #        K_a_co2 = 4.4668e-7         # from Wikipedia Carbonic acid (German page)
    #        return problem.eq_co2 **2 == problem.c_co2 * K_a_co2
    #simulknock_optimization_problem.H_eq_co2 = pe.Constraint(rule=H_eq_co2)
 
    # def convert_unit_for(problem):
    #         return problem.c_formate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_for_forward] - problem.v[idx_for_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_for = pe.Constraint(rule=convert_unit_for)
    # def H_eq_formate(problem):
    #         K_a_formate = 1.7989e-4     # from https://doi.org/10.1002/ejoc.201700931
    #         K_b_formate = 5.559e-11
    #         return problem.eq_formate **2 == problem.c_formate * K_b_formate
    # simulknock_optimization_problem.H_eq_formate = pe.Constraint(rule=H_eq_formate)
 
    # def convert_unit_fum(problem):
    #         return problem.c_fumarate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_fum_forward] - problem.v[idx_fum_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_fum = pe.Constraint(rule=convert_unit_fum)
    # def H_eq_fumarate(problem):
    #         K_a_fumarate = 9.3325e-4    # from Wikipedia fumaric acid, no exact match
    #         K_b_fumarate = 1.0715e-11
    #         return problem.eq_fumarate **2 == problem.c_formate * K_b_fumarate
    # simulknock_optimization_problem.H_eq_fumarate = pe.Constraint(rule=H_eq_fumarate)
 
    #def convert_unit_gln(problem):
    #        return problem.c_glutamine *1000 *problem.v[idx_bm_forward] == (problem.v[idx_gln_forward] - problem.v[idx_gln_backwards]) * problem.X
    #simulknock_optimization_problem.convert_unit_gln = pe.Constraint(rule=convert_unit_gln)
    #def H_eq_glutamine(problem):
    #        K_a_glutamine = 6.3096e-3    # from Wikipedia glutamine
    #        return problem.eq_glutamine **2 == problem.c_glutamine * K_a_glutamine
    #simulknock_optimization_problem.H_eq_glutamine = pe.Constraint(rule=H_eq_glutamine)
 
    # def convert_unit_glu(problem):
    #         return problem.c_glutamate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_glu_forward] - problem.v[idx_glu_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_glu = pe.Constraint(rule=convert_unit_glu)
    # def H_eq_glutamate(problem):
    #         K_a_glutamate = 7.9433e-3    # from https://www.google.com/url?sa=t&rct=j&q=&esrc=s&source=web&cd=&ved=2ahUKEwj3odCY9NaAAxUm7rsIHfxHC5sQFnoECA4QAQ&url=https%3A%2F%2Fwww.researchgate.net%2Fprofile%2FEleni_Karinou%2Fpublication%2F303416707_Karinou_et_al-2013-Molecular_Microbiologysup-1%2Fdata%2F5742c84208ae298602ee5e65%2FKarinou-et-al-2013-Molecular-Microbiologysup-1.pdf&usg=AOvVaw3Nt50T33raxMpEgTlPjiLM&opi=89978449
    #         K_b_glutamate = 1.2589e-12
    #         return problem.eq_glutamate **2 == problem.c_glutamate * K_b_glutamate
    # simulknock_optimization_problem.H_eq_glutamate = pe.Constraint(rule=H_eq_glutamate)
 
    # def convert_unit_lac(problem):
    #         return problem.c_lactate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_lac_forward] - problem.v[idx_lac_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_lac = pe.Constraint(rule=convert_unit_lac)
    # def H_eq_lactate(problem):
    #         K_a_lactate = 1.3804e-4     # from https://doi.org/10.1002/ejoc.201700931
    #         K_b_lactate = 7.2444e-11
    #         return problem.eq_lactate **2 == problem.c_lactate * K_b_lactate
    # simulknock_optimization_problem.H_eq_lactate = pe.Constraint(rule=H_eq_lactate)
 
    # def convert_unit_mal(problem):
    #         return problem.c_malate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_mal_forward] - problem.v[idx_mal_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_mal = pe.Constraint(rule=convert_unit_mal)
    # def H_eq_malate(problem):
    #         K_a_malate = 3.9811e-4      # from Wikipedia malic acid
    #         K_b_malate = 2.5119e-11
    #         return problem.eq_malate **2 == problem.c_malate * K_b_malate
    # simulknock_optimization_problem.H_eq_malate = pe.Constraint(rule=H_eq_malate)
 
    # def convert_unit_nh4(problem):
    #         return problem.c_ammonium *1000 *problem.v[idx_bm_forward] == (problem.v[idx_nh4_forward] - problem.v[idx_nh4_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_nh4 = pe.Constraint(rule=convert_unit_nh4)
    # def H_eq_ammonium(problem):
    #         K_a_ammonium = 5.623e-10      # from Zumdahl 10th edition
    #         return problem.eq_ammonium **2 == problem.c_ammonium * K_a_ammonium
    # simulknock_optimization_problem.H_eq_ammonium = pe.Constraint(rule=H_eq_ammonium)
                                                                   
    # def convert_unit_pi(problem):
    #         return problem.c_phosphate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_pi_forward] - problem.v[idx_pi_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_pi = pe.Constraint(rule=convert_unit_pi)
    # def H_eq_phosphate(problem):
    #         K_a_phosphate = 4.2658e-13   # from https://en.wikipedia.org/wiki/Monohydrogen_phosphate
    #         return problem.eq_phosphate **2 == problem.c_phosphate * K_a_phosphate
    # simulknock_optimization_problem.H_eq_phosphate = pe.Constraint(rule=H_eq_phosphate)
 
    # def convert_unit_pyr(problem):
    #         return problem.c_pyruvate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_pyr_forward] - problem.v[idx_pyr_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_pyr = pe.Constraint(rule=convert_unit_pyr)
    # def H_eq_pyruvate(problem):
    #         K_a_pyruvate = 3.1623e-3    # from Wikipedia pyruvic acid
    #         K_b_pyruvate = 3.1623e-12
    #         return problem.eq_pyruvate **2 == problem.c_pyruvate* K_b_pyruvate
    # simulknock_optimization_problem.H_eq_pyruvate = pe.Constraint(rule=H_eq_pyruvate)

    # def convert_unit_succ(problem):
    #         return problem.c_succinate *1000 *problem.v[idx_bm_forward] == (problem.v[idx_succ_forward] - problem.v[idx_succ_backwards]) * problem.X
    # simulknock_optimization_problem.convert_unit_succ = pe.Constraint(rule=convert_unit_succ)
    # def H_eq_succinate(problem):
    #         K_a_succinate = 6.3095e-5   # from Wikipedia succinic acid 
    #         K_b_succinate = 1.5849e-10
    #         return problem.eq_succinate **2 == problem.c_succinate* K_b_succinate
    # simulknock_optimization_problem.H_eq_succinate = pe.Constraint(rule=H_eq_succinate)


    def proton_balance(problem):
        # [H+] = c_strong,pH + c_control,acid - c_control,base
        # seperate constraint to incorporate weak pH balance and keep control acid/base unit in [mol/L] -> more practical
        return problem._aux_proton_balance == problem.proton_balance_strong + problem.c_pH_control_acid - problem.c_pH_control_base  # [mmol/L] = [mmol/L] + [mmol/L] + [mmol/L] (aux variables do not serve any analytical purpose except for _aux_proton_balance, which is the H+ concentration)
    # weak part (add to line above if needed):
    # + problem.eq_co2 + problem.eq_glutamine - problem.eq_acetate - problem.eq_oxogluterate + problem.eq_co2 - problem.eq_formate - problem.eq_fumarate + problem.eq_glutamine 
    # - problem.eq_glutamate - problem.eq_lactate - problem.eq_malate - problem.eq_pyruvate - problem.eq_succinate + problem.eq_ammonium  + problem.eq_phosphate

    simulknock_optimization_problem.proton_balance = pe.Constraint(rule=proton_balance)
    
    
    def _aux_pH_sign_change(problem):
        # needed becaue gurobi general constraint cant do both (log and *(-1))
        return problem.pH == -(problem.pH_negative-3) # [-] = [-]
    
    simulknock_optimization_problem._aux_pH_sign_change = pe.Constraint(rule=_aux_pH_sign_change) 

    # implementation of CPM for pH-inhibition 
    # gamma = (pH - pH_min)(pH - pH_max) / ((pH - pH_min)(pH - pH_max) - (pH - pH_opt)^2)
    #
    # split up in 3 constraints, since Gurobi can only go up to second order
    def _aux_growth_inhibition_squared_term1(problem):
        return problem._aux_inhib_squared_term == (problem.pH - parameters['CPM_lower_pH']['Value']) * (problem.pH - parameters['CPM_upper_pH']['Value']) # [-] = ([-] - [-]) * ([-] - [-])

    simulknock_optimization_problem._aux_growth_inhibition_squared_term = pe.Constraint(rule=_aux_growth_inhibition_squared_term1)

    def _aux_growth_inhibition_squared_term2(problem):
        return problem._aux_inhib_squared_term2 == (problem.pH - parameters['CPM_optimum_pH']['Value'])**2 # [-] = ([-] - [-])

    simulknock_optimization_problem._aux_growth_inhibition_squared_term2 = pe.Constraint(rule=_aux_growth_inhibition_squared_term2)

    def growth_inhibition_factor(problem):
        return problem.growth_inhibition * (problem._aux_inhib_squared_term - problem._aux_inhib_squared_term2) ==  problem._aux_inhib_squared_term # [-] * ([-] - [-]) = [-]

    simulknock_optimization_problem.growth_inhibition_factor = pe.Constraint(rule=growth_inhibition_factor)


    # Mass balance target chemical for reactor level
    def mass_balance_target_chem(problem):
        # dilution rate is replaced by cell growth rate
        return problem.v[idx_target_chem_forward] * M_target_chem * problem.X - problem.P * problem.v[idx_bm_forward] == 0 # [mmol/g_CDW/h] * [g/mmol] * [g_CDW/L] - [g/L] * [1/h] = [-]

    simulknock_optimization_problem.mass_balance_target_chem = pe.Constraint(rule=mass_balance_target_chem)

    # certain reactions should not be knocked out
    def reaction_not_to_target(problem, reaction_idx):
        return problem.y[reaction_idx] == 1

    simulknock_optimization_problem.reaction_not_to_target = pe.Constraint(set_reactions_not_to_target, rule=reaction_not_to_target)

    # Blocked reactions are set to 0
    def blocked_reaction(problem, reaction_idx):
        return problem.y[reaction_idx] == 0

    simulknock_optimization_problem.blocked_reaction = pe.Constraint(set_blocked_reactions, rule=blocked_reaction)

    # Limit number of knockouts below maximum allowed number of knockouts
    def limit_number_of_knockouts(problem):
        return sum((1 - problem.y[i]) for i in problem.set_possible_knockouts) == num_knockouts

    simulknock_optimization_problem.limit_number_of_knockouts = pe.Constraint(rule=limit_number_of_knockouts)

    if network_reduction:
        # Create link for sections. i and j are called from the tuples created by optknock_optimization_problem.sections
        def link_within_section(problem, i, j):
            return problem.y[sections[i][0]] == problem.y[sections[i][j]]

        simulknock_optimization_problem.link_within_section = pe.Constraint(simulknock_optimization_problem.sections, rule=link_within_section)


    # 2.2 Network level constraints
    # 2.2.1 Equality constraints
    ## Michaelis-Menten Kinetics on glc uptake rate
    ## REFORMULATION: for now, introduce additional variable MM for rational part of MM kinetic
    #if kinetic_type == "Michaelis-Menten":
    #    def kinetics_MM(problem):
    #        # MM has the form (Substrate)/(Substrate+K_S*M_substrate)
    #        return problem.v[idx_substrate_uptake] == v_kin_max * problem.rational_term # [mmol/g_CDW/h] = [mmol/g_CDW/h] * [-]
    #
    #    simulknock_optimization_problem.kinetics_MM = pe.Constraint(rule=kinetics_MM)
    #
    #    # Link reformulated term to rational
    #    def kinetics_reformulation_rational(problem):
    #        # rational_term = (Substrate)/(Substrate+K_S*M_substrate)
    #        return problem.rational_term * (problem.Substrate + K_S * M_substrate) == problem.Substrate # [-] * ([g/L] + [mmol/L] * [g/mmol]) = [g/L]
    #
    #    simulknock_optimization_problem.kinetics_reformulation_rational = pe.Constraint(rule=kinetics_reformulation_rational)
    #
    #    def growth_inhibition_constr(problem):
    #        # introduce growth inhibition to MM kinetics
    #        return problem.v[idx_bm_forward] <= problem.growth_inhibition * v_bm_max # [1/h] <= [-] * [1/h]
    #              
    #    simulknock_optimization_problem.growth_inhibition_constr = pe.Constraint(rule=growth_inhibition_constr)
    
    if kinetic_type == "monod":
        # Monod Equation bm = bm_max * S/(S+K_S) * growth_inhibition, rearranged to S, gets inserted into Substrate balance
        def kinetics_substrate_reformulation(problem):
            return problem.rational_term_substrate * ((v_kin_max * problem.growth_inhibition) - problem.v[idx_bm_forward]) == problem.v[idx_bm_forward] # [-] * (([1/h] * [-] - [1/h])) = [1/h]

        simulknock_optimization_problem.kinetics_substrate_reformulation = pe.Constraint(rule=kinetics_substrate_reformulation)

    # 2.2.1.1 Primal equality constraints
    # Mass balance for all metabolites:
    def mass_balance_metabolites(problem, metabolite_idx):
        return sum(S[metabolite_idx, j] * problem.v[j] for j in row_list_of_nonzero_columns_S[metabolite_idx]) == b[metabolite_idx]

    simulknock_optimization_problem.mass_balance_metabolites = pe.Constraint(simulknock_optimization_problem.set_metabolites, rule=mass_balance_metabolites)

    #if kinetic_type == "Michaelis-Menten":
    #    # 2.2.1.2 Dual equality constraints
    #    def dual_constr(problem, reaction_idx):
    #        return sum(S_trans[reaction_idx, j] * (problem.lambda_1[j]) for j in
    #                   row_list_of_nonzero_columns_S_trans[reaction_idx]) + problem.mu_ub[reaction_idx] - problem.mu_lb[reaction_idx] + sum(Q_trans[reaction_idx, j] * problem.mu_add_constr[j] for j in
    #            problem.set_add_constr) + problem.mu_kinetics * \
    #               c_kin[reaction_idx] == c_obj[reaction_idx]  # - problem.lambda_2[j]
    #
    #    simulknock_optimization_problem.dual_constr = pe.Constraint(simulknock_optimization_problem.set_reactions_irrev, rule=dual_constr)
    #
    #    # strong duality: primal objective =dual objective
    #    def strong_duality(problem):
    #        return sum(c_obj[i] * problem.v[i] for i in problem.set_reactions_irrev) == -sum(
    #            (B[i, j] * problem.y[j]) * problem.mu_lb[i] * lb[i] for i in problem.set_reactions_irrev for j in row_list_of_nonzero_columns_B[i]) + sum(
    #            (B[i, j] * problem.y[j]) * problem.mu_ub[i] * ub[i] for i in problem.set_reactions_irrev for j in
    #            row_list_of_nonzero_columns_B[i]) + sum(d[i] * problem.mu_add_constr[i] for i in
    #                                                    problem.set_add_constr) + problem.mu_kinetics * v_kin_max * problem.rational_term
    #
    #    simulknock_optimization_problem.strong_duality = pe.Constraint(rule=strong_duality)

    if kinetic_type == "monod":
        # 2.2.1.2 Dual equality constraints
        def dual_constr(problem, reaction_idx):
            return sum(S_trans[reaction_idx, j] * (problem.lambda_1[j]) for j in
                       row_list_of_nonzero_columns_S_trans[reaction_idx]) + problem.mu_ub[reaction_idx] - problem.mu_lb[
                       reaction_idx] == c_obj[reaction_idx]  # - problem.lambda_2[j]

        simulknock_optimization_problem.dual_constr = pe.Constraint(simulknock_optimization_problem.set_reactions_irrev, rule=dual_constr)

        # strong duality: primal objective =dual objective
        def strong_duality(problem):
            return sum(c_obj[i] * problem.v[i] for i in problem.set_reactions_irrev) == -sum(
                (B[i, j] * problem.y[j]) * problem.mu_lb[i] * lb[i] for i in problem.set_reactions_irrev for j in
                row_list_of_nonzero_columns_B[i]) + sum(
                (B[i, j] * problem.y[j]) * problem.mu_ub[i] * ub[i] for i in problem.set_reactions_irrev for j in
                row_list_of_nonzero_columns_B[i]) 

        simulknock_optimization_problem.strong_duality = pe.Constraint(rule=strong_duality)

    # 2.2.2 Inequality constraints on the network level
    # Lower bounds on v
    def reaction_lower_bound(problem, reaction_idx):
        return lb[reaction_idx] * sum(
            B[reaction_idx, j] * problem.y[j] for j in row_list_of_nonzero_columns_B[reaction_idx]) <= problem.v[reaction_idx]

    simulknock_optimization_problem.reaction_lower_bound = pe.Constraint(simulknock_optimization_problem.set_reactions_irrev, rule=reaction_lower_bound)

    # Upper bounds bounds on v
    def reaction_upper_bound(problem, reaction_idx):
        return problem.v[reaction_idx] <= ub[reaction_idx] * sum(
            B[reaction_idx, j] * problem.y[j] for j in row_list_of_nonzero_columns_B[reaction_idx])

    simulknock_optimization_problem.reaction_upper_bound = pe.Constraint(simulknock_optimization_problem.set_reactions_irrev, rule=reaction_upper_bound)

    # Additional linear(!) constraints, defined during the preprocessing
    # Unless otherwise specified, contains 2 constraints:
    # v[biomass]>=f*v[biomass][Wild type], which imposes that at least a fraction f of the wild type growth rate is achieved at the optimal solution
    # compared to simulknock, wild type constraint is removed here for SimulKnockReactor
    # v[ATPM]>= MAINTENANCE, the non growth associated maintenance (MAINTENANCE) must be supplied, else the cell dies

    def add_lin_constr(problem, add_constr_idx):
        return sum(Q[add_constr_idx, j] * problem.v[j] for j in row_list_of_nonzero_columns_Q[add_constr_idx]) <= d[add_constr_idx]

    # simulknock_optimization_problem.add_lin_constr = pe.Constraint(simulknock_optimization_problem.set_add_constr, rule=add_lin_constr)

    # 3 Objective
    # SimulKnock:           max STY
    # SimulKnockReactor:    min Process cost

    def obj_rule_cost(problem):
        # minimize Cost
        # output is [$ USD/h]
        # power of compressor is factorized by 1e+3, since it was computed in [kW] and the input to this equation is of the unit type [W]
        # cost_STR and cost_compressor are factorized by *1000 to reformulate from [kUSD] to [USD]
        # target chem is excluded, since annual production is user input
        if numbering_up == True:
            # Cost/hr + numbering up, reactor amount is included in reactor_outflow -> no change needed for realted terms
            return (problem.reactor_outflow_combined * 1000 * (problem.Substrate_feed*parameters['price_substrate']['Value'] * (1e-3) + problem.c_pH_control_acid *1e-3* parameters['M_acid']['Value'] * parameters['price_acid']['Value']   + problem.c_pH_control_base * 1e-3 * parameters['M_base']['Value'] * parameters['price_base']['Value']  ) + \
                (problem.cooling_agent_flow / parameters['density_water']['Value']) * parameters['price_cool_ag']['Value'] * problem.reactor_amount + ((1e+3 *problem.power_input + 1e+3 * problem.power_compressor + 1e+3 * problem.power_pump) * parameters['price_power']['Value'] * problem.reactor_amount) + problem.reactor_amount * ((problem.cost_STR + problem.cost_compressor)*1000/(parameters['t_amortization']['Value'] * parameters['t_annual']['Value'])))\

            # [m3/h] * [L/m3] * ([g/L] * [USD/kg] * [kg/g] + [mmol/L] * [mol/mmol] * [kg/mol] * [USD/kg] + [mmol/L] * [mol/mmol] * [kg/mol] * [USD/kg]) + [kg/h] * [m3/kg] * [USD/m3] * [-] + ([kg/h] * [m3/kg] * [USD/m3] * [-]) + ([W] + [W/kW]*[kW] + [W]) * [USD/W/h] + [-] * ([USD/h]) + ([USD/h] + [USD/h]) * [h/a] * [a]
        else:
            # Cost/hr 
            return problem.reactor_outflow * 1000 * ((problem.Substrate_feed)*parameters['price_substrate']['Value'] * (1e-3)   + problem.c_pH_control_acid * parameters['M_acid']['Value'] * parameters['price_acid']['Value']   + problem.c_pH_control_base * parameters['M_base']['Value'] * parameters['price_base']['Value']  ) + \
                (problem.cooling_agent_flow / parameters['density_water']['Value']) * parameters['price_cool_ag']['Value'] + ((1e+3 * problem.power_input + 1e+3 * problem.power_compressor + 1e+3 * problem.power_pump) * 1 * parameters['price_power']['Value']  ) + ((problem.cost_STR + problem.cost_compressor)*1000/(parameters['t_amortization']['Value'] * parameters['t_annual']['Value']))
            # [m3/h] * [L/m3] * ([g/L] * [USD/kg] * [1e-3] + [mol/L] * [kg/mol] * [USD/kg] + [mol/L] * [kg/mol] * [USD/kg]) + [kg/h] * [m3/kg] * [USD/m3] + ([W] + [W/kW]*[kW] + [W]) * [USD/W/h] + [-] * ([USD/h]) + ([USD/h] + [USD/h]) * [h/a] * [a]
        
    simulknock_optimization_problem.obj = pe.Objective(rule=obj_rule_cost, sense=pe.minimize)

    return simulknock_optimization_problem
