Attribute VB_Name = "H2"
Option Explicit
Function rho(ByVal T As Double) As Double
    rho = 0.0813 * (273 / T)  'implicit units of kg/m^3
End Function
Function Cp(ByVal T As Double) As Double
    Cp = 1.4498 * 10 ^ 4 + _
       -0.5894 * T + _
       1.0771 * 10 ^ -3 * T ^ 2   'implicit units of m^2/(s^2*K)
End Function
Function k_cond(ByVal T As Double) As Double
    k_cond = 0.182 * (T / 300) ^ 0.76  '(kg m)/(sec^3*K)
End Function
Function mu(ByVal T As Double) As Double
    mu = 8.963 * 10 ^ -6 * (T / 300) ^ 0.67
End Function
Function alpha(ByVal T As Double) As Double
    alpha = k_cond(T) / (rho(T) * Cp(T))
End Function

