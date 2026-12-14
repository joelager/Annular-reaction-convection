Attribute VB_Name = "v_equation"
Option Explicit
'Use this module to define the equations for the velocity profile


Function a(ByVal T_dum As Double) As Double
     a = H2.mu(T_dum)  'T_dum, eventually
End Function
Function b(ByVal r_dum As Double, ByVal T_dum As Double) As Double
    b = H2.mu(T_dum) / r_dum  'T_dum eventually
End Function
Function c() As Double
    c = 0#
End Function
Function d(ByVal x_dum As Double) As Double
    d = -dp_dz(x_dum)
End Function
Function f(ByVal T As Double, ByVal v_z As Double, ByVal w_silane As Double) As Double
    f = total.rho(T, w_silane) * v_z
End Function

Function dp_dz(ByVal x As Double) As Double
    Dim initial, amplitude, entry_length As Double
    initial = -0.5 * 0.3         '0.5 is 15 slpm
    amplitude = 0  '0.8  set to tame initial section not sure how to use?
    entry_length = 0.15  '150 mm
    
    dp_dz = initial + initial * (x / entry_length)
End Function
