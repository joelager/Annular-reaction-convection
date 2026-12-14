Attribute VB_Name = "total"
Option Explicit
Function rho(ByVal T As Double, ByVal w_silane As Double)
    rho = (w_silane) * silane.rho(T) + (1 - w_silane) * H2.rho(T)
    
End Function
