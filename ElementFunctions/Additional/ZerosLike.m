function Zeros = ZerosLike(numberOfRows, Reference)
% zeros(numberOfRows,1) of the same type as Reference: double, or CasADi SX inside CasadiJacobian
    if isa(Reference,'casadi.SX')
        Zeros = casadi.SX.zeros(numberOfRows,1);
    else
        Zeros = zeros(numberOfRows,1);
    end
end