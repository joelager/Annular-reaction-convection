Attribute VB_Name = "Solver"
Option Explicit


Sub tridiagonal_solver(A_matrix, B_vector, n, x_vector)
    'These arguments should all pass by reference
    'This means that x_vector should be updated when a empty or old vector is passed
    'First I will try this one from the web
    Dim alpha(maxsize), gamma(maxsize), y(maxsize) As Double
    Dim i, j As Integer
      
    alpha(0) = A_matrix(0, 0)
    gamma(0) = A_matrix(0, 1) / alpha(0)
    y(0) = B_vector(0) / alpha(0)        'nomenclature is row, column, 1st row is 00, 01
                                    '  2nd row is 10 11 12  b a c in his notation
  
    For i = 1 To n - 1
        alpha(i) = A_matrix(i, i) - A_matrix(i, i - 1) * gamma(i - 1)
        If i <> n - 1 Then
             gamma(i) = A_matrix(i, i + 1) / alpha(i) 'I.e don't do this for last row
        End If
        y(i) = (B_vector(i) - A_matrix(i, i - 1) * y(i - 1)) / alpha(i)
       
    Next i

        x_vector(n - 1) = y(n - 1) 'to start

        For i = n - 2 To 0 Step -1
                x_vector(i) = y(i) - gamma(i) * x_vector(i + 1)
        Next i

End Sub



