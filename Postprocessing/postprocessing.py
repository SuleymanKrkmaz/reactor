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
@file: postprocessing
@author: Anita Lisa Ziegler, Marc-Daniel Stumm, Tim Prömper, Clemens Kortmann, Luis Schrade, Ilias Ouzlim, Ashutosh Manchanda, Alexander Mitsos
@description: File responsible for postprocessing the optimization results.
'''

import sys
#enable imports beyond top-level
sys.path.append('..')

import util.read_metabolic_network_parameters as csv_parameter_reader
import numpy as np
import pandas as pd
import pyomo.environ as pe
import openpyxl
import os

def postprocess_knockouts(problem, network_name):
    '''
    display knockouts and write them to a .txt file
    '''

    sol_y=np.array([])
    for i in problem.set_reactions_ori:
        sol_y=np.append(sol_y, pe.value(problem.y[i]))
    # Use of 0.9 to not catch values of y slightly below integrality tolerance, e.g., 0.999999
    reaction_knockout=np.where(sol_y<0.9)[0]
    reaction_knockout=np.intersect1d(reaction_knockout,problem.set_possible_knockouts.data())

    # no need to load reaction names for the illustrative problem
    if network_name == "illustrative_problem":
        print()
        print("Knockouts:\n")
        print(sol_y)
        print()

        knockout_string = ""

    # load reaction names and ids
    else:
        DF_reactions=pd.read_csv(f"../Preprocessing/output/{network_name}/reaction_names_and_ids.csv",usecols=[1,2])
        print()
        print("Knockouts:\n")
        print(DF_reactions.iloc[reaction_knockout,:])
        print(sol_y)
        print()

        # write knockouts to file
        with open('output/knockouts.txt', 'w') as output_file:
            output_file.write(str(DF_reactions.iloc[reaction_knockout,:]))

        knockout_string = '| '.join(DF_reactions.iloc[reaction_knockout,:].values.flatten())

        # Save sol_y to a text file
        np.savetxt('output/sol_y.txt', sol_y)
    
    return sol_y, knockout_string

def postprocess_vars(problem, network_name, target_chemical, substrate_name):
    '''
    display the most important variables and write them to a .csv file
    '''

    # Read all important indices from csv files
    # Input: string containing the folder where the csv files are;
    # Output: indices of biomass reaction, the target chemical and the glucose and oxygen reaction
    output_dir = f'../Preprocessing/output/{network_name}/'
    [idx_bm_forward, idx_glc_backwards, idx_substrate_uptake, idx_o2_backwards,
         idx_target_chem_forward] = csv_parameter_reader.preprocessing_metabolic_network_indices_parameters(output_dir,target_chemical,substrate_name)

    # store important variables in dictionary
    names = [
            'Space-time yield',
            'Product concentration',
            'Biomass concentration',
            'Substrate concentration in feed',
            'biomass flux (growth rate)',
            'Substrate uptake rate',
            'Flux target chemical'
            ]

    values = [
            pe.value(problem.obj),
            pe.value(problem.P),
            pe.value(problem.X),
            pe.value(problem.Substrate_feed),
            pe.value(problem.v[idx_bm_forward]),
            pe.value(problem.v[idx_substrate_uptake]),
            pe.value(problem.v[idx_target_chem_forward])
            ]
    
    units = [
            'g/L/h',
            'g/L',
            'g_(Cell Dry Weight)/L',
            'g/L',
            '1/h',
            'mmol/g_(Cell Dry Weight)/h',
            'mmol/g_(Cell Dry Weight)/h'
            ]

    variables = {'name':names,
                'value':values,
                'unit': units
                  }
    
    #export variables
    output = pd.DataFrame.from_dict(variables).transpose()

    output.to_csv("output/important_variables.csv", index=False)

    # display variables
    for i in range(len(names)):
        print(names[i] + ": " + str(values[i]) + ' ' + units[i])

def create_results_excel_file(filename):
    # Function to create results file
    # Writes the header specification if not specified elsewhere

    # :param filename: The name of the Excel file.
    workbook=openpyxl.Workbook()
    # Access the default (active) sheet
    sheet = workbook.active
    sheet.title = "Result_summary"


    
    create_header(sheet)
    # Save the updated workbook.
    workbook.save(filename)

def create_header(sheet):
    # Function to create the header, either if the workbook is created or if the sheet is created
    headers = [ "Target",	"# KOs",	"Production Capacity [kg/a]",	"Numbering up?",	"Network name",	"Objective [$/h]",	"Cost Power [$/h]",	"Cost Substrate [$/h]",	"Cost pH [$/h]",
               	"Cost CAPEX Reactor [kUSD]", "Cost CAPEX Reactor [$/h]",	"Cost CAPEX Compressor [kUSD]","Cost CAPEX Compressor [$/h]",	"Cost Cooling [$/h]",	"Column2",	"X [g/L]",	"P [g/L]",	"Substrate_feed  [g/L]",	"Column3",
                "Metabolic heat generation [kW]",	"OUR molar [mmol/L/h]",	"Power pump [kW]",	"Cooling agent flow [kg/h]",	"Column4",	"Reactor amount [-]",	"Volume reactor [m3]",
                "Mole flow O2 [mol/h]",	"Reactor outflow [m3/h]",	"kla [1/s]",	"Power input [kW]",	"Power compressor [kW]",	"Column5",	"Volume culture [m3]",	"Volume gas [m3]",
                "Column6",	"pH [-]",	"concentration control acid [mmol/L]",	"concentration control base [mmol/L]",	"Growth inhibition [-]",	"Proton balance [mmol/L]",	"Column7",
                "Flux substrate [mmol/g_CDW/h]",	"Flux product [mmol/g_CDW/h]",	"Flux oxygen [mmol/g_CDW/h]",	"Flux biomass growth [1/h]",	"Substrate concentration [g/L]",
                "Space-time yield [g/L/h]",	"Column8",	"Knockouts [ID | Name]"]
     # Find the last row with data.
    last_row = sheet.max_row if sheet.max_row is not None else 0

    # Set font of header to bold
    font= openpyxl.styles.Font(bold=True)

    #Draw border around each cell
    thin_border = openpyxl.styles.Border(left=openpyxl.styles.Side(style='thin'),
                         right=openpyxl.styles.Side(style='thin'),
                         bottom=openpyxl.styles.Side(style='thick'))
    # Align text to be centered
    alignment = openpyxl.styles.Alignment(horizontal='center')


    # Append headers with bold font and borders
    for col_num, header in enumerate(headers, start=1):
        cell = sheet.cell(row=1, column=col_num)
        cell.value = header  
        cell.font = font  
        cell.border = thin_border  
        cell.alignment= alignment

def write_to_excel_sheet(filename, sheet_name, data):
    # Wrapper function that first checks whether file exists before appending
    # If file doesn't exist, creates the file

    # :param filename: The name of the Excel file.
    # :param sheet_name: The name of the sheet within the Excel file.
    # :param data: A list of rows, where each row is a list of values to be inserted into separate columns.

    if not os.path.exists(filename):
        create_results_excel_file(filename)
    else:
        pass
    append_to_excel_sheet(filename, sheet_name, data)


def append_to_excel_sheet(filename, sheet_name, data):
    # Function to capture results for postprocessing
    # Append new data below existing data in an Excel sheet.

    # :param filename: The name of the Excel file.
    # :param sheet_name: The name of the sheet within the Excel file.
    # :param data: A list of rows, where each row is a list of values to be inserted into separate columns.
    
    # Note: At this point, the workbook must exist
    workbook = openpyxl.load_workbook(filename)

    
    # Select the specified sheet or create one if it doesn't exist.
    if sheet_name in workbook.sheetnames:
        sheet = workbook[sheet_name]
    else:
        sheet = workbook.create_sheet(sheet_name)
        create_header(sheet)

    # Find the last row with data.
    last_row = sheet.max_row if sheet.max_row is not None else 0

    # Append new data below existing data.
    for row_values in data:
        last_row += 1
        sheet.append(row_values)

    # Save the updated workbook.
    workbook.save(filename)  

def write_vars_to_excel(simulknock, parameters, result_excel_name, input_numbering_up, input_target_chemical, input_num_knockouts, input_production_capacity, network_name, knockout_string):
    '''calculate cost values and export variables to excel results file '''
    
    if input_numbering_up == True:
        # power_compressor is multiplied by factor 1000 to reformulate from [kW] to [W]
        cost_CAPEX_reactors = simulknock.reactor_amount.value * simulknock.cost_STR.value # [kUSD] = [-] * [kUSD]
        cost_CAPEX_compressors = simulknock.reactor_amount.value * simulknock.cost_compressor.value # [kUSD] = [-] * [kUSD]
        cost_power = (1e+3) * (simulknock.power_input.value + simulknock.power_compressor.value + simulknock.power_pump.value) * parameters['price_power']['Value'] * simulknock.reactor_amount.value # [USD/h] = [W/kW]*([kW] + [kW] + [kW]) * [USD/Wh] * [-]
        cost_pH = ((1e-3) * simulknock.c_pH_control_acid.value * parameters['M_acid']['Value'] * parameters['price_acid']['Value'] + (1e-3) * simulknock.c_pH_control_base.value * parameters['M_base']['Value'] * parameters['price_base']['Value']  ) * 1000 * simulknock.reactor_outflow.value * simulknock.reactor_amount.value # ([mol/mmol] * [mmol/L] * [kg/mol] * [USD/kg] + [mol/mmol] * [mmol/L] * [kg/mol] * [USD/kg]) * [L/m3] * [m3/h] * [-]
        cost_substrate = simulknock.reactor_outflow.value * simulknock.reactor_amount.value * simulknock.Substrate_feed.value*parameters['price_substrate']['Value'] # [USD/h] = [m3/h] * [g/L] * [USD/kg]
        cost_cooling = (simulknock.cooling_agent_flow.value / parameters['density_water']['Value']) * parameters['price_cool_ag']['Value'] * simulknock.reactor_amount.value # [USD/h] = [kg/h] / [kg/m3] *[$/m3]
        hourly_cost_reactor = cost_CAPEX_reactors * 1000 / (parameters['t_amortization']['Value'] * parameters['t_annual']['Value']) # [USD/h] = kUSD * [USD] / [kUSD] / ([a]  * [h] / [a])
        hourly_cost_compressor = cost_CAPEX_compressors * 1000 / (parameters['t_amortization']['Value'] * parameters['t_annual']['Value']) # [USD/h] = kUSD * [USD] / [kUSD] / ([a]  * [h] / [a])
    else:
        cost_power = (1e+3) * (simulknock.power_input.value + simulknock.power_compressor.value + simulknock.power_pump.value) * parameters['price_power']['Value'] # [USD/h] = [W/kW] * ([kW] + [kW] + [kW] ) * [USD/Wh] 
        cost_pH = ((1e-3) * simulknock.c_pH_control_acid.value * parameters['M_acid']['Value'] * parameters['price_acid']['Value'] + (1e-3) * simulknock.c_pH_control_base.value * parameters['M_base']['Value'] * parameters['price_base']['Value']  ) * 1000 * simulknock.reactor_outflow.value # ([mol/mmol] * [mmol/L] * [kg/mol] * [USD/kg] + [mol/mmol] * [mmol/L] * [kg/mol] * [USD/kg]) * [L/m3] * [m3/h]
        cost_substrate = simulknock.reactor_outflow.value * simulknock.Substrate_feed.value*parameters['price_substrate']['Value'] # [USD/h] = [m3/h] * [g/L] * [USD/kg]
        cost_cooling=(simulknock.cooling_agent_flow.value / parameters['density_water']['Value']) * parameters['price_cool_ag']['Value'] * simulknock.reactor_amount.value # [USD/h] = [kg/h] / [kg/m3] *[$/m3]
        hourly_cost_reactor = simulknock.cost_STR.value * 1000 / (parameters['t_amortization']['Value'] * parameters['t_annual']['Value']) # [USD/h] = kUSD * [USD] / [kUSD] / ([a]  * [h] / [a])
        hourly_cost_compressor = simulknock.cost_compressor.value * 1000 / (parameters['t_amortization']['Value'] * parameters['t_annual']['Value']) # [USD/h] = kUSD * [USD] / [kUSD] / ([a]  * [h] / [a])
    # Define K_S again for monod kinetics
    K_S = parameters['K_S_Monod']['Value'] # [g/L]

    # power_compressor factorized by *(1e+3) since it is given in [kW], but [W] is required for the computations
    mole_flow_O2 = simulknock.OUR_molar.value * simulknock.volume_culture.value    # [mol/h] = [mmol/L/h] * [m3]
    substrate_concentration = simulknock.rational_term_substrate.value * K_S       # [g/L] = [-] * [g/L]
    STY = simulknock.P.value * simulknock.flux_biomass.value                       # [g/L/h] = [g/L] * [1/h]

    # Appending results to an Excel sheet
    # Data to append to the results excel file
    if input_numbering_up == True:
        data_to_append = [
                [ input_target_chemical, input_num_knockouts, input_production_capacity, input_numbering_up, network_name,
                pe.value(simulknock.obj), cost_power, cost_substrate, cost_pH, cost_CAPEX_reactors,hourly_cost_reactor, cost_CAPEX_compressors,hourly_cost_compressor,  cost_cooling, "",
                simulknock.X.value, simulknock.P.value, simulknock.Substrate_feed.value, "",
                simulknock.met_heat_gen.value, simulknock.OUR_molar.value, simulknock.power_pump.value, simulknock.cooling_agent_flow.value, "",
                simulknock.reactor_amount.value, simulknock.volume_reactor.value, mole_flow_O2, simulknock.reactor_outflow.value, simulknock.STR_kla.value, simulknock.power_input.value, simulknock.power_compressor.value,"",
                simulknock.volume_culture.value, simulknock.volume_gas.value, "",
                simulknock.pH.value, simulknock.c_pH_control_acid.value, simulknock.c_pH_control_base.value, simulknock.growth_inhibition.value, simulknock._aux_proton_balance.value, "",
                simulknock.flux_substrate.value, simulknock.flux_product.value, simulknock.flux_oxygen.value, simulknock.flux_biomass.value, substrate_concentration, STY, "",
                knockout_string]]
    else:
        data_to_append = [
                [ input_target_chemical, input_num_knockouts, input_production_capacity, input_numbering_up, network_name,
                pe.value(simulknock.obj), cost_power, cost_substrate, cost_pH, simulknock.cost_STR.value,hourly_cost_reactor, simulknock.cost_compressor.value,hourly_cost_compressor,cost_cooling, "",
                simulknock.X.value, simulknock.P.value, simulknock.Substrate_feed.value,"",
                simulknock.OUR_molar.value, simulknock.power_pump.value, simulknock.cooling_agent_flow.value, "",
                1, simulknock.volume_reactor.value, mole_flow_O2, simulknock.reactor_outflow.value, simulknock.STR_kla.value, simulknock.power_input.value, simulknock.power_compressor.value,"",
                simulknock.pH.value, simulknock.c_pH_control_acid.value, simulknock.c_pH_control_base.value, simulknock.growth_inhibition.value, simulknock._aux_proton_balance.value, "",
                simulknock.flux_substrate.value, simulknock.flux_product.value, simulknock.flux_oxygen.value, simulknock.flux_biomass.value, substrate_concentration, STY, "",
                knockout_string]]
    # Check whetheer excel file exists, if not, create the excel file including the headers
    if not os.path.exists(f'output/{result_excel_name}'):
        create_results_excel_file(f'output/{result_excel_name}')
    else:
        pass

    # call of append function for results excel
    append_to_excel_sheet(f'output/{result_excel_name}', "Result_summary", data_to_append)


def check_bounds(variables):
    '''check variables for active bounds'''

    # define list that contains variables that do not need to be checked for active bounds
    exclusion_list = ["mu_ub", "mu_lb", "lambda_1", "mu_add_constr", "mu_kinetics", "v(", "y("]

    for var in variables:
        var_name = var.VarName
        var_lb = var.LB
        var_ub = var.UB
        var_value = var.X
        
        # exclude respective variables
        if any(excluded_var in var_name for excluded_var in exclusion_list):
            continue
        
        # status of the variable
        status = "inactive"
        if abs(var_lb - var_value) <= 1e-6:
            status = "active on lb"
        elif abs(var_ub - var_value) <= 1e-6:
            status = "active on ub"

        print(f"{var_name}: {var_lb} <= {var_value} <= {var_ub} -> {status}")


# Printout of variables at the end of the optimization (optional)
'''print("Costs |", "Power:", cost_power," Substrate:", cost_substrate," pH control:", cost_pH, "| hourly CAPEX Reactor:", simulknock.cost_STR.value,"| hourly CAPEX Compressor:", simulknock.cost_compressor.value)
print( )
print("OUR:", simulknock.OUR_molar.value,"| Power Comp:", simulknock.power_compressor.value,"| Power Pump:", simulknock.power_pump.value)
print("BioM Conc:", simulknock.X.value,"| P Conc:", simulknock.P.value, "| Substrate feed", simulknock.Substrate_feed.value, "| Cooling feed", simulknock.cooling_agent_flow.value)
print("u_s:", simulknock.sup_velocity.value,"| Reactor Volume:", simulknock.aux_volume_STR.value / 2, "| Broth volume:", simulknock.volume_culture.value, "| Power:", simulknock.power_input.value)
print("pH:", simulknock.pH.value, "| concentration pH-Acid:", simulknock.c_pH_control_acid.value,"| concentration pH-Base:", simulknock.c_pH_control_base.value)        
print("growth inhibition factor:", simulknock.growth_inhibition.value, "| proton-balance:", simulknock._aux_proton_balance.value, "| strong proton-balance:", simulknock.proton_balance_strong.value)'''
