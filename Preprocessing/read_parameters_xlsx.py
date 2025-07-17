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

"""
@file: read_parameters_xlsx.py
@author: Anita Lisa Ziegler, Marc-Daniel Stumm, Tim Prömper, Clemens Kortmann, Luis Schrade, Ilias Ouzlim, Ashutosh Manchanda, Alexander Mitsos
@description: File for reading the parameters of the Optimization Problem from the corresponding xlsx file
"""
import os
import pandas as pd 

def load_SimulKnockReactor_parameters():
    '''read parameters for SimulKnockReactor from the corresponding .xlsx file'''

    parameters_DF = pd.read_excel(io=os.path.join(os.path.dirname(__file__),'SimulKnockReactor_parameters.xlsx'), sheet_name="1", index_col=0, skiprows=0, header=0, usecols="B,C")   #.iloc[:, 0]   
    parameters = parameters_DF.transpose().to_dict()
    return parameters

def load_SimulKnock_parameters():
    '''read parameters for SimulKnock from the corresponding .xlsx file'''

    parameters_DF = pd.read_excel(io=os.path.join(os.path.dirname(__file__),'SimulKnock_parameters.xlsx'), sheet_name="1", index_col=0, skiprows=0, header=0, usecols="B,C")   #.iloc[:, 0]   
    parameters = parameters_DF.transpose().to_dict()
    return parameters