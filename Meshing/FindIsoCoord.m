function [xi,eta] = FindIsoCoord(X,U,point)
    % the iteration runs on numbers (also when CasADi builds the Jacobian)
    UNumeric = NumericValue(U);
    pointNumeric = NumericValue(point);

    r = Nm_2412(0,0)*(X + UNumeric);        
    Xi = [0;0];
    while (norm(r - pointNumeric) > 1e-6) 
          Jac = [Nm_2412_xi(Xi(1),Xi(2))*(X+UNumeric) Nm_2412_eta(Xi(1),Xi(2))*(X+UNumeric)];   
          Xi = Xi - Jac^-1 * (r - pointNumeric);  
          % removing numerical overflow near the edge
          Xi(1)  = max(min(Xi(1), 1), -1);
          Xi(2)  = max(min(Xi(2), 1), -1); 
          r = Nm_2412(Xi(1),Xi(2))*(X + UNumeric);
    end    

    % CasADi: one symbolic Newton step from the converged point -> exact derivative of xi, eta
    if isa(U,'casadi.SX') || isa(point,'casadi.SX')
        Jac = [Nm_2412_xi(Xi(1),Xi(2))*(X+U) Nm_2412_eta(Xi(1),Xi(2))*(X+U)];
        Xi = Xi - Jac \ (Nm_2412(Xi(1),Xi(2))*(X + U) - point);
    end

    xi = Xi(1);
    eta = Xi(2);