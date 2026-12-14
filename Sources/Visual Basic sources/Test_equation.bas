Attribute VB_Name = "Test_equation"
Option Explicit
Const alpha_diffusivity As Double = 7.4 * 10 ^ -7
Const k As Double = 1.6
Const q_0 As Double = 100
Const h_bar As Double = 100
Const T_inf = 273 + 20
Function f(ByVal r_dum As Double, ByVal T_dum As Double) As Double
    f = (1 / alpha_diffusivity)   'test for steady state
End Function
Function a(ByVal r_dum As Double, ByVal T_dum As Double) As Double
     a = 1
End Function
Function b(ByVal r_dum As Double, ByVal T_dum As Double) As Double
    b = 0
End Function
Function c(ByVal r_dum As Double, ByVal T_dum As Double) As Double
    c = 0#
End Function
Function d(ByVal r_dum As Double, ByVal T_dum As Double)
    d = 0#
End Function
Function g_00() As Double
    g_00 = -q_0 / k
End Function
Function g_01() As Double
    g_01 = 0
End Function
Function g_n0() As Double
    g_n0 = (h_bar / k) * T_inf
End Function
Function g_n1() As Double
    g_n1 = -h_bar / k
End Function
