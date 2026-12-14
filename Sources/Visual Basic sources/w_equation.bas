Attribute VB_Name = "w_equation"
Option Explicit
Function a(ByVal T_dum As Double, ByVal w_silane As Double) As Double
     a = total.rho(T_dum, w_silane) * silane.diffusion_coeff(T_dum)
End Function
Function b(ByVal r_dum As Double, ByVal T_dum As Double, ByVal w_silane As Double) As Double
    b = (total.rho(T_dum, w_silane) * silane.diffusion_coeff(T_dum)) / r_dum  'T_dum eventually
End Function
Function c() As Double
    c = 0#
End Function
Function d() As Double
    d = 0
End Function
Function f(ByVal T As Double, ByVal v_z As Double, ByVal w_silane As Double) As Double
    f = (total.rho(T, w_silane) * v_z) * 1
End Function
Function g_00() As Double  'inner wall
    g_00 = 0
End Function
Function g_01(ByVal T As Double) As Double
    g_01 = silane.reaction_rate(T) / silane.diffusion_coeff(T)
End Function
Function g_n0() As Double  'outer wall
    g_n0 = 0
End Function
Function g_n1() As Double
    g_n1 = 0
End Function
