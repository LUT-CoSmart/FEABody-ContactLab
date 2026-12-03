function Stiffness = CasadiJacobian(Body1,Body2,AimFunction)
% Exact Jacobian of the contact force by CasADi, for any AimFunction
    import casadi.*
    uSymbolic = SX.sym('u', Body1.nx + Body2.nx);
    uNumeric  = [Body1.u(:); Body2.u(:)];
    NumericValue([], uSymbolic, uNumeric);   % NEW: lets the helpers take decisions at the current u

    Body1.u = uSymbolic(1:Body1.nx);
    Body2.u = uSymbolic(Body1.nx+1:end);
    ForceSymbolic = AimFunction(Body1,Body2);

    StiffnessFunction = Function('Stiffness', {uSymbolic}, {jacobian(ForceSymbolic, uSymbolic)});
    Stiffness = full(StiffnessFunction(uNumeric));
end