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
@file: main_reactor_seq
@author: Anita Lisa Ziegler, Marc-Daniel Stumm, Tim Prömper, Clemens Kortmann, Luis Schrade, Ilias Ouzlim, Alexander Mitsos
@description: File responsible for running the bioreactor optimization problem
'''

import sys
import importlib
# enable imports beyond top-level
sys.path.append('..')
sys.modules["OptKnock"] = importlib.import_module("01_OptKnock")
import OptKnock.optknock_constructor as optimization_problem_constructor # type: ignore
import reactorOpt_construction as optimization_problem_constructor_reactor
from Preprocessing import read_parameters_xlsx
from Postprocessing import postprocessing
import pyomo.environ as pe
import os
from gurobipy import *
from gurobipy import GRB

# Optimization problem construction
# Inputs:
# 1) network_name :Name of metabolic network of interest
# currently supports:
# - "e_coli_core": E.coli core network(DOI: 10.1128/ecosalplus.10.2.1 )
# - "iML1515": at the time of writing this file, the most extensive E.coli MG1655 metabolic network available (PMID: 29020004)
# 2) target_chemical: name of target chemical of interest in form of reaction id (e.g., EX_ac_e for acetate in iML1515)
# 3) substrate: name of substrate (C-source) supplied to the medium. Currently all other C-sources are then set to be 0 // The substrate used is glucose. Alternative substrates are also possible, the price has to be adjusted accordingly.
# 4) kinetic_type: choice between "Michaelis-Menten" and "monod" in SimulKnock. "monod" is recommended in SimulKnockReactor, due to computing time and pH-model
# 5) num_knockouts: the maximum number of knockouts
# SimulKnockReactor inputs:
# 6) production_capacity: yearly production capacity of the process, has to be met by SimulKnockReactor
# 7) t_annual: yearly working hours to achieve capacity
# 8) t_amortization: number of years over which investment cost is distributed
# 9) numbering_up and numbering_up_ub: numbering_up is a boolean value to enable numbering up of reactors, numbering_up_ub is the maximum allowable amount of reactors
# Output:
# SimulKnockReactor: pyomo Concretemodel: optimization problem maximizing the space time yield of the target chemical under
# mass balance constraints for the process quantities, with an embedded metabolic network level being reformulated to a
# single-level problem through strong duality

# input variables 
instance_name = "Sequential_e_coli_core_reduced"
network_name=("e_coli_core_reduced")
input_target_chemical = "EX_for_e"
input_num_knockouts = 1
input_production_capacity = 1000    # [kg/a]
input_numbering_up = True           # when True, instead of optimizing one single STR, SimulKnockReactor will optimize a number of STRs in parallel, can fix infeasible process conditions but is more time consuming computationally
input_heat = 'correlation'
input_network_reduction = True
result_excel_name = "Results.xlsx"
threads=12

optknock = optimization_problem_constructor.construct_optknock(network_name=network_name,
                                                                  target_chemical=input_target_chemical, substrate_name="EX_glc__D_e_reverse",
                                                                     num_knockouts=input_num_knockouts)

# check for an output folder. If none exists, create one
if not os.path.exists('output'):
    os.mkdir('output')
if not os.path.exists(f'output/{instance_name}'):
   os.mkdir(f'output/{instance_name}')

optknock.write(filename=f"output/{instance_name}/{instance_name}.lp", io_options={"symbolic_solver_labels": True})
# Solve optimization problem
# SolverFactory('gurobi').solve(model, tee=True)
opt = pe.SolverFactory('gurobi')
#opt.options['presolve'] = 1
opt.options['threads'] = threads
opt.options['IntFeasTol'] = 1e-9
#opt.options['FeasibilityTol'] = 1e-9
opt.options['IntegralityFocus'] = 1
#opt.options['MIPFocus'] = 2
opt.options['NumericFocus']=3
# Problem is nonconvex due to kinetics
opt.options['NonConvex'] = 2
opt.options['MIPGap']=1e-3

result_obj = opt.solve(optknock, logfile=f'output/{instance_name}/optknock.log', tee=True)
str=f'output/{instance_name}/optknock.txt'
with open(str, 'w') as output_file:
    optknock.pprint(output_file)
    output_file.close()

# display knockouts and write them to txt file
sol_y, knockout_string = postprocessing.postprocess_knockouts(optknock, network_name)

# load parameters for SimulKnockReactor from Excel
parameters = read_parameters_xlsx.load_SimulKnockReactor_parameters()

if input_numbering_up == True:
    input_max_amount_STR = parameters['n_upper_R']['Value']      # upper limit of allowable reactors, set to 1 if running without numbering up
else:
    input_max_amount_STR = 1       # not actually used in this case, but implementation of necessary if conditions would be tedious


# construct SimulKnockReactor optimization problem
reactor = optimization_problem_constructor_reactor.construct_simulknock(network_name, target_chemical= input_target_chemical, substrate_name="EX_glc__D_e_reverse", numbering_up = input_numbering_up, heat = input_heat, max_amount_STR = input_max_amount_STR,
                                                                   kinetic_type="monod", knockouts = sol_y, production_capacity=input_production_capacity, parameters = parameters) 
#simulknock.write(filename="output/simulknock.lp", io_options={"symbolic_solver_labels":True})

opt = pe.SolverFactory('gurobi_persistent')

# create piecewise linear approximations for non-quadratic constraints
opt.set_instance(reactor, symbolic_solver_labels=True)
model = opt._solver_model
model.update()

# defining FuncPieceError yields best results but has higher computing time | use when GenConstraint Violation is high at the end of solver log
model.addGenConstrPow(model.getVarByName("spec_power"), model.getVarByName("STR_kla_aux"), 0.7, "gf", "FuncNonlinear=1")
model.addGenConstrPow(model.getVarByName("sup_velocity"), model.getVarByName("sup_velocity_aux"), 0.2, "af", "FuncNonlinear=1")
model.addGenConstrPow(model.getVarByName("aux_volume_STR"), model.getVarByName("aux_cost_STR"), 0.6, "bf", "FuncNonlinear=1")
model.addGenConstrPow(model.getVarByName("power_compressor"), model.getVarByName("aux_cost_compressor"), 0.82, "cf", "FuncNonlinear=1")
model.addGenConstrLogA(model.getVarByName("_aux_proton_balance"), model.getVarByName("pH_negative"), 10.0, "log10", "FuncNonlinear=1")

# auxiliary variables for gas hold-up computations
model.addGenConstrPow(model.getVarByName("spec_power"), model.getVarByName("spec_power_aux"), 0.29, "hold-up1", "FuncNonlinear=1")
model.addGenConstrPow(model.getVarByName("sup_velocity"), model.getVarByName("sup_velocity_eps_aux"), 0.6, "hold-up2", "FuncNonlinear=1")

model.update()
model.printStats()

#opt.options['ms_enable']=1
opt.options['OutputFlag'] = 1
opt.options['threads']= threads
opt.options['presolve'] = 2             # can reduce computing times, but can result in high constraint violation
#opt.options['IntFeasTol'] = 1e-6
opt.options['FeasibilityTol'] = 1e-9
opt.options['IntegralityFocus'] = 1
opt.options['Cuts'] = 3
#opt.options['Heuristics'] = 0.1
#opt.options['MinRelNodes']=100
opt.options['MIPGap'] = 0.001

# high-level solution strategy 
# default 0 - balanced, 1 - finding feasible solutions quickly, 2 - focus more attention on proving optimality, 3 - if the best objective bound is moving very slowly (or not at all
#opt.options['MIPFocus'] = 0                 # helpful parameter, experimenting can result in reduction of computing times

opt.options['NumericFocus'] = 3             # Effort spent on numeric accuracy, default 0, 1-3 increase effort with 3 being highest, recommended when calculating weak pH
# Problem is nonconvex due to kinetics
opt.options['NonConvex'] = 2
opt.options['ScaleFlag'] = 0
# opt.options['ImproveStartGap'] = 0.01


# solve SimulKnockReactor
result_reac = opt.solve(reactor, logfile='test_cplex.log', warmstart=False, tee=True, save_results=False)


# What to do if model is infeasible
# compute IIS will give compute infeasible part of problem, can take quite a while - so should be disabled if not wanted
# Otherwise, will add infeasible as the result in the Excel file for the current run
model = opt._solver_model    
if model.Status == GRB.INFEASIBLE:
    data_to_append = [[ input_target_chemical, input_production_capacity, input_numbering_up,"", "infeasible"]]
    postprocessing.write_to_excel_sheet(f'output/{result_excel_name}', "Result_summary", data_to_append)
    
    model.computeIIS()
    model.write(f'output/{input_num_knockouts}_{input_production_capacity}_{input_target_chemical}_{network_name}.ilp')
else:
    # Write solution file
    solution_filename = f"output/{input_num_knockouts}_{input_production_capacity}_{input_target_chemical}_{network_name}.sol"
    model.write(solution_filename)

    # display knockouts and write them to .txt file
    sol_y, knockout_string = postprocessing.postprocess_knockouts(reactor, network_name)

    # Postprocessing of variables

    # calculate cost values and export variables to excel results file 
    postprocessing.write_vars_to_excel(reactor, parameters, result_excel_name, input_numbering_up, input_target_chemical, input_num_knockouts, input_production_capacity, network_name, knockout_string)

    # Call variables from model to check for active bounds
    variables = model.getVars()
    postprocessing.check_bounds(variables)

