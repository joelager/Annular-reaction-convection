Attribute VB_Name = "Global_declarations"
Option Explicit
Global Const maxsize = 1000              'for arrays
Global n, m As Integer                   'number of points in the radial and x (time) direction
Global Const r_inner As Double = 1.5 * 10 ^ -3       'hashimoto inner radius, 2 mm
Global Const r_outer As Double = 12.5 * 10 ^ -3      'hashimoto outer radius, 7.5 (units of m)

Global Const x_start As Double = 0
Global Const x_end As Double = 0.15  '150 mm down the tube

Global Const T_inner As Double = 273 + 750     'set rod T here
Global Const T_outer As Double = 273 + 20


