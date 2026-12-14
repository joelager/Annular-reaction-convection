Attribute VB_Name = "silane"
Option Explicit
Function rho(ByVal T As Double) As Double
    rho = 1.434 * (273 / T)  'implicit units of kg/m^3
End Function
Function diffusion_coeff(ByVal T As Double) As Double
    diffusion_coeff = 2 * 10 ^ -5 * (T / 300) ^ 1.5 'm^2/sec
End Function
Function reaction_rate(ByVal T As Double) As Double
    reaction_rate = 3.88 * 10 ^ 6 * Exp((-1.948 * 10 ^ 4) / T)
End Function
