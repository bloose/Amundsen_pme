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
def Xesol_old(S, T):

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
    
    # convert T to scaled temperature
    temp_S = np.log(np.subtract(298.15,T) / np.add(273.15,T))
    
    #% constants from fit procedure of Hamme and Emerson 2004 to Wood and Caputi data
    A0_xenon = -7.48588;
    A1_xenon = 5.08763;
    A2_xenon = 4.22078;
    B0_xenon = -8.17791e-3;
    B1_xenon = -1.20172e-2;

    
    #% Eqn (1) of Hamme and Emerson 2004
    conc_Xe = np.exp(A0_xenon + A1_xenon * temp_S + A2_xenon*np.power(temp_S,2) + S*(B0_xenon + B1_xenon*temp_S));

    return conc_Xe

    