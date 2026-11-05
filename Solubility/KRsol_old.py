# -*- coding: utf-8 -*-
"""
    Gas Solubility Package for Python
        Version 1.0 Feb 16, 2016
        Author:  Brice Loose, Graduate School of Oceanography, URI.
        Email: bloose@uri.edu

    Many of the functions included here were ported from Roberta Hamme's
    Matlab Solubility functions. Roberta Hamme (rhamme@uvic.ca)
    
    % Xesol   Solubility of Xe in sea water
    %=========================================================================
    % Xesol Version 1.2 1/11/2007
    %          Author: Roberta C. Hamme (University of Victoria)
    %
    % USAGE:  concXe = Xesol(S,T)
    %
    % DESCRIPTION:
    %    Solubility (saturation) of xenon (Xe) in sea water
    %    at 1-atm pressure of air including saturated water vapor
    %
    % INPUT:  (if S and T are not singular they must have same dimensions)
    %   S = salinity    [PSS]
    %   T = temperature [degree C]
    %
    % OUTPUT:
    %   concXe = solubility of Xe  [umol/kg] 
    % 
    % AUTHOR:  Roberta Hamme (rhamme@ucsd.edu)
    %
    % REFERENCE:
    %    R. Hamme fit to data of
    %    D. Wood and R. Caputi (1966) "Solubilities of Kr and Xe in fresh and sea water"
    %    U.S. Naval Radiological Defense Laboratory, Technical Report USNRDL-TR-988, 
    %    San Francisco, CA, pp. 14.
    %
    % DISCLAIMER:
    %    This software is provided "as is" without warranty of any kind.  
    %=========================================================================
    
    % CALLER: general purpose
    % CALLEE: none

"""
def KRsol_old(S, T):

    import numpy as np

    #----------------------
    # Check input parameters
    #----------------------
    #Python Takes care of this...

    # CHECK S,T dimensions and verify consistent
    if np.size(np.shape(T))>1:
        mt,nt=np.shape(T)
    else:
        mt = np.size(T)
        nt = 0
    if np.size(np.shape(S))>1:
        ms,ns=np.shape(S)
    else:
        ms = np.size(S)
        ns = 0

    # Check that T&S have the same shape or are singular
    if (ms != mt) or (ns != nt):
        print ("Arsol: S & T must have same dimensions or be singular")
        return

    #------
    # BEGIN
    #------
    
    #% convert T to scaled temperature
    temp_abs = T + 273.15;
    
    #% constants from Table 2 Weiss and Kyser for mL/kg
    A1_krypton = -112.6840;
    A2_krypton = 153.5817;
    A3_krypton = 74.4690;
    A4_krypton = -10.0189;
    B1_krypton = -0.011213;
    B2_krypton = -0.001844;
    B3_krypton = 0.0011201;
    

    #% Eqn (7) of Weiss and Kyser
    conc_Kr = np.exp(A1_krypton + A2_krypton*100/temp_abs + A3_krypton*np.log(temp_abs/100) + A4_krypton*temp_abs/100 + S*(B1_krypton + B2_krypton*temp_abs/100 + B3_krypton*np.power(temp_abs/100,2)));
    
    #% Convert concentration from mL/kg to umol/kg
    #% Molar volume at STP is calculated from Dymond and Smith (1980) "The virial coefficients of pure gases and mixtures", Clarendon Press, Oxford.
    conc_Kr = conc_Kr / 22.3511e-3;

    return conc_Kr

    