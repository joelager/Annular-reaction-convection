Attribute VB_Name = "Construct"
Option Explicit
Sub T_matrix(A_mat, B_vec, n, del_x, del_r, r, v_previous, T_previous, w_previous)
    
    Dim i As Integer
    
    B_vec(0) = -1 * T_previous(0)
    B_vec(n - 1) = -1 * T_previous(n - 1)  'Assume that these do not change
           
    'Make beginning A values here

    A_mat(0, 0) = -1                     'These will change for flux BCs
    A_mat(0, 1) = 0                      '-1 0 0 0 0 ...
    
    
    A_mat(n - 1, n - 2) = 0  ' ... 0 0 0 0 -1)
    A_mat(n - 1, n - 1) = -1
    

    For i = 1 To n - 2    'Using nomenclature of my MathCAD program
        A_mat(i, i - 1) = 2 * del_x * T_Equation.a(r(i), T_previous(i)) _
                               - 1 * del_x * del_r * T_Equation.b(r(i), T_previous(i))
        
        
        A_mat(i, i) = -2 * del_r ^ 2 * T_Equation.f(r(i), T_previous(i), v_previous(i), w_previous(i)) _
                                 - 4 * del_x * T_Equation.a(r(i), T_previous(i)) _
                                 + 2 * del_x * del_r ^ 2 * T_Equation.c(r(i), T_previous(i))
        
        A_mat(i, i + 1) = 2 * del_x * T_Equation.a(r(i), T_previous(i)) _
                           + 1 * del_x * del_r * T_Equation.b(r(i), T_previous(i))
                               
        B_vec(i) = -2 * del_x * del_r ^ 2 * T_Equation.d(r(i), T_previous(i)) _
                      - 2 * del_r ^ 2 * T_Equation.f(r(i), T_previous(i), v_previous(i), w_previous(i)) * T_previous(i)
    Next i
    
End Sub
Sub test_matrix(A_mat, B_vec, n, del_x, del_r, r, T_previous)
    'to correct set up BCs for fluxes at the boundaries
     
    Dim i As Integer
    
    B_vec(0) = 1# * del_r * Test_equation.g_00 + _
               -0.5 * ((del_r ^ 2 * Test_equation.f(r(0), T_previous(0))) / del_x) * T_previous(0)
    
    B_vec(n - 1) = del_r * Test_equation.g_n0 _
                   + 0.5 * ((del_r ^ 2 * Test_equation.f(r(n - 1), T_previous(n - 1))) / del_x) * T_previous(n - 1)
                   
                                   
     
           
     'Make beginning A values here

    A_mat(0, 0) = -1 * (1 _
                       + 0.5 * ((del_r ^ 2 * Test_equation.f(r(0), T_previous(0))) / del_x) _
                       + del_r * Test_equation.g_01)
    
    
                                              'Flux BCs , should del_x (time in other schemes)
    A_mat(0, 1) = 1                       ' appear here somehow??
    
    
    A_mat(n - 1, n - 2) = -1  ' ... 0 0 0 0 -1)
    A_mat(n - 1, n - 1) = 1 - del_r * Test_equation.g_n1 + 0.5 * ((del_r ^ 2 * Test_equation.f(r(n - 1), T_previous(n - 1))) / del_x)
    

    For i = 1 To n - 2    'This part of the matrix is independent of the BCs
        A_mat(i, i - 1) = 2 * del_x * Test_equation.a(r(i), T_previous(i)) _
                        - 1 * del_x * del_r * Test_equation.b(r(i), T_previous(i))
        
        
        A_mat(i, i) = -2 * del_r ^ 2 * Test_equation.f(r(i), T_previous(i)) _
                     - 4 * del_x * Test_equation.a(r(i), T_previous(i)) _
                     + 2 * del_x * del_r ^ 2 * Test_equation.c(r(i), T_previous(i))
        
        A_mat(i, i + 1) = 2 * del_x * Test_equation.a(r(i), T_previous(i)) _
                        + 1 * del_x * del_r * Test_equation.b(r(i), T_previous(i))
                               
        B_vec(i) = -2 * del_x * del_r ^ 2 * Test_equation.d(r(i), T_previous(i)) _
                  - 2 * del_r ^ 2 * Test_equation.f(r(i), T_previous(i)) * T_previous(i)
    Next i
    

End Sub

Sub v_matrix(A_mat, B_vec, n, del_x, del_r, r, v_previous, T_previous, w_previous, ByVal x_dum As Double)
    Dim i As Integer
    
    B_vec(0) = -1 * v_previous(0)
    B_vec(n - 1) = -1 * v_previous(n - 1)  'Assume that these do not change
           
    'Make beginning A values here

    A_mat(0, 0) = -1                     'These will change for flux BCs
    A_mat(0, 1) = 0                      '-1 0 0 0 0 ...
    
    
    A_mat(n - 1, n - 2) = 0  ' ... 0 0 0 0 -1)
    A_mat(n - 1, n - 1) = -1
    

    For i = 1 To n - 2    'Using nomenclature of my MathCAD program
        A_mat(i, i - 1) = 2 * del_x * v_equation.a(T_previous(i)) _
                               - 1 * del_x * del_r * v_equation.b(r(i), T_previous(i))
        
        
        A_mat(i, i) = -2 * del_r ^ 2 * v_equation.f(T_previous(i), v_previous(i), w_previous(i)) _
                                 - 4 * del_x * v_equation.a(T_previous(i)) _
                                 + 2 * del_x * del_r ^ 2 * v_equation.c()
        
        A_mat(i, i + 1) = 2 * del_x * v_equation.a(T_previous(i)) _
                           + 1 * del_x * del_r * v_equation.b(r(i), T_previous(i))
                               
        B_vec(i) = -2 * del_x * del_r ^ 2 * v_equation.d(x_dum) _
                      - 2 * del_r ^ 2 * v_equation.f(T_previous(i), v_previous(i), w_previous(i)) * v_previous(i)
    Next i
    
End Sub

Sub w_matrix(A_mat, B_vec, n, del_x, del_r, r, v_previous, T_previous, w_previous)
 Dim i As Integer
    
    B_vec(0) = 1# * del_r * w_equation.g_00 + _
               -0.5 * ((del_r ^ 2 * w_equation.f(T_previous(0), v_previous(0), w_previous(0))) / del_x) * v_previous(0)
    
    B_vec(n - 1) = del_r * w_equation.g_n0 _
                   + 0.5 * ((del_r ^ 2 * w_equation.f(T_previous(n - 1), v_previous(n - 1), w_previous(n - 1))) / del_x) * v_previous(n - 1)
                   
                                   
     
           
     'Make beginning A values here

    A_mat(0, 0) = -1 * (1 _
                       + 0.5 * ((del_r ^ 2 * w_equation.f(T_previous(0), v_previous(0), w_previous(0))) / del_x) _
                       + del_r * w_equation.g_01(T_previous(0)))
    
    
                                              'Flux BCs , should del_x (time in other schemes)
    A_mat(0, 1) = 1                       ' appear here somehow??
    
    
    A_mat(n - 1, n - 2) = -1  ' ... 0 0 0 0 -1)
    A_mat(n - 1, n - 1) = 1 - del_r * w_equation.g_n1 + 0.5 * ((del_r ^ 2 * w_equation.f(T_previous(n - 1), v_previous(n - 1), w_previous(n - 1))) / del_x)
    

    For i = 1 To n - 2    'This part of the matrix is independent of the BCs
        A_mat(i, i - 1) = 2 * del_x * w_equation.a(T_previous(i), w_previous(i)) _
                        - 1 * del_x * del_r * w_equation.b(r(i), T_previous(i), w_previous(i))
        
        
        A_mat(i, i) = -2 * del_r ^ 2 * w_equation.f(T_previous(i), v_previous(i), w_previous(i)) _
                     - 4 * del_x * w_equation.a(T_previous(i), w_previous(i)) _
                     + 2 * del_x * del_r ^ 2 * w_equation.c()
        
        A_mat(i, i + 1) = 2 * del_x * w_equation.a(T_previous(i), w_previous(i)) _
                        + 1 * del_x * del_r * w_equation.b(r(i), T_previous(i), w_previous(i))
                               
        B_vec(i) = -2 * del_x * del_r ^ 2 * w_equation.d() _
                  - 2 * del_r ^ 2 * w_equation.f(T_previous(i), v_previous(i), w_previous(i)) * w_previous(i)
    Next i
End Sub

