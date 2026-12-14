Attribute VB_Name = "T_Equation"
Option Explicit
'Use this module to define the equation - put all the BCs here

Const alpha_diffusivity As Double = 1.554 * 10 ^ -4 'H2 at 1 atm and 300 K
Const flow As Double = 3.3333333 * 10 ^ -5          '2 slpm

Const pi_value As Double = 3.14159

Function f(ByVal r_dum As Double, ByVal T_dum As Double, ByVal v_dum As Double, ByVal w_silane As Double) As Double
    f = ((total.rho(T_dum, w_silane) * H2.Cp(T_dum)) / H2.k_cond(T_dum)) * v_dum
End Function
Function a(ByVal r_dum As Double, ByVal T_dum As Double) As Double
     a = 1
End Function
Function b(ByVal r_dum As Double, ByVal T_dum As Double) As Double
    b = 1 / r_dum
End Function
Function c(ByVal r_dum As Double, ByVal T_dum As Double) As Double
    c = 0#
End Function
Function d(ByVal r_dum As Double, ByVal T_dum As Double)
    d = 0#
End Function
Function v_FD(ByVal r_dum As Double) As Double
    Dim v_bar As Double
    Dim r_mean As Double
    
    'Note log(z) is the log base e
    
    v_bar = flow / (pi_value * (r_outer ^ 2 - r_inner ^ 2))
    r_mean = ((r_outer ^ 2 - r_inner ^ 2) / (2 * Log(r_outer / r_inner))) ^ 0.5
    
    v_FD = 2 * v_bar * _
        ((r_outer ^ 2 - r_dum ^ 2 - 2 * r_mean ^ 2 * Log(r_outer / r_dum)) _
        / (r_outer ^ 2 + r_inner ^ 2 - 2 * r_mean ^ 2))
    
End Function

