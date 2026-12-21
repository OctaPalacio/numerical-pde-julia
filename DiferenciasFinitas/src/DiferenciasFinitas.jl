module DiferenciasFinitas

using LinearAlgebra
import Plots


function meshgrid(x,y)
  X = [xi for yi in y, xi in x]
  Y = [yi for yi in y, xi in x]
  return X, Y
end

function metodo_explicito(r,h,T_f,f)
  x = h:h:2-h
  y = h:h:2-h

  #creo las matriz
  L = length(x)
  diag_inf = ones(L-1)
  diag = -2*ones(L)
  diag_sup = ones(L-1)
  A = Tridiagonal(diag_inf,diag,diag_sup)

  #armo el vector f
  X,Y = meshgrid(x,y)
  u_0 = f.(X,Y)
  for i in 1:T_f
    u_1 = u_0 .+ r*(A*u_0 + u_0*A)
    u_0 = u_1
  end

  return u_0
end


function metodo_CrankNicholson(r,h,T_f,f)
  x = h:h:2-h
  y = h:h:2-h

  #creo las matriz
  L = length(x)
  diag_inf = ones(L-1)
  diag = -2*ones(L)
  diag_sup = ones(L-1)
  A = Tridiagonal(diag_inf,diag,diag_sup)

  #armo el vector f
  X,Y = meshgrid(x,y)
  u_0_matriz = f.(X,Y)

  #Creo las dos matrices que me quedan a cada lado de la igualdad
  Id = Diagonal(ones(L))
  A_Bloques_x = kron(Id,A)
  A_Bloques_y = kron(A,Id)


  #armo la matriz u_0 como vector
  u_0 = vec(u_0_matriz)

  #Creo la matriz Identidad de N*N
  Id_2 = Diagonal(ones(length(u_0)))
  B = Id_2 -(1/2)*r*A_Bloques_x -(1/2)*r*A_Bloques_y #matriz que multiplica u_n
  C = Id_2 +(1/2)*r*A_Bloques_x +(1/2)*r*A_Bloques_y

  for i in 1:T_f
    u_1 = B \ (C*u_0)
    u_0 = u_1
  end

  #armo el vector u_1 como matriz
  u_final = reshape(u_0,L,L)

  return u_final

end

function metodo_Adi(r,h,T_f,f)
  x = h:h:2-h
  y = h:h:2-h

  #creo las matriz
  L = length(x)
  diag_inf = ones(L-1)
  diag = -2*ones(L)
  diag_sup = ones(L-1)
  A = Tridiagonal(diag_inf,diag,diag_sup)

  #armo el vector f
  X,Y = meshgrid(x,y)
  u_0 = f.(X,Y)
  #Creo las dos matrices que me quedan a cada lado de la igualdad
  B = I -(1/2)*r*A  #matriz que multiplica u_n
  C = I +(1/2)*r*A
  #invierto B
  invB = inv(B)
  for i in 1:T_f
    u_i = B\(u_0*C)
    u_1 = C*u_i*invB
    u_0 = u_1
  end

  return u_0

end

export metodo_explicito
export metodo_Adi
export metodo_CrankNicholson

end # module DiferenciasFinitas
