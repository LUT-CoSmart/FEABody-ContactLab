function [approach,backtrack] = ApproachSettings(approachBasis,approachSubtype,ContactPointfunc,...
                                GapfuncPairs,Perturbation,PointsofInterest,ContactBody,TargetBody,alpha,PenetrationTol,backtrackTrue)
    
    if nargin < 11
        backtrack.meaning = true;
    else    
        backtrack.meaning = backtrackTrue;% staring back track for the best solution to find an equlibrium
    end

    if nargin < 12      % no theta given: skew-symmetric Nitsche
        theta = -1;
    end
    approach.theta = theta;

    approach.lambda.meaning = [];
    approach.lambda.imax = 1; % activation maximal iterations for augumemted algorithms 
    approach.perturbation = Perturbation;
    approach.ContactPointfunc = ContactPointfunc;
    approach.numberOfPoints = PointsofInterest.n;

    if approachSubtype == "Augumented Lagrange" || approachSubtype == "penalty-Nitsche" || approachSubtype == "Augumented Nitsche" ...
       || approachSubtype == "penalty-Nitsche-jump"     
        [InitialContactPoints,~] = ContactPointfunc(ContactBody);
        approach.lambda.meaning = zeros(size(InitialContactPoints,1),1);
        approach.lambda.imax = 100;
    end
    
    % h  = min(ContactBody.Lx/ContactBody.nElems.x, TargetBody.Lx/TargetBody.nElems.x);
    hC = min(vecnorm(diff(ContactBody.P0(ContactBody.contact.nodalid,:)),2,2));
    hT = min(vecnorm(diff(TargetBody.P0(TargetBody.contact.nodalid,:)),2,2));
    h  = min(hC,hT); % propsed by Claude - do compare all for any orientation 
    
    approach.penalty = alpha*max(ContactBody.E,TargetBody.E)/h;  

    % sanity check, that approach and subtype are correlating 
    if approachBasis == "Lagrange"
       allowed = ["Lagrange","perturbed Lagrange"];  

       if ~any(approachSubtype == allowed)
          warning("Invalid approachSubtype for approachBasis='Lagrange, substituted to Lagrange'");
          approachSubtype = "Lagrange";
       end

       approach.Name = approachSubtype; 
       AimFunction = GapfuncPairs; 

    elseif approachBasis == "Penalty"
        
        allowed = ["Penalty", "Nitsche", "penalty-Nitsche", "Augumented Nitsche", "Augumented Lagrange", "penalty-Nitsche-jump"];
                             
        if ~any(approachSubtype == allowed)
          warning("Invalid approachSubtype for approachBasis='Penalty, substituted to Penalty");
          approachSubtype = "Penalty";          
        end
        
        approach.Name = approachSubtype; 

        if approachSubtype == "Augumented Lagrange"
            AimFunction = @(Body1,Body2,approach) AugmentedContactForce(Body1,Body2,approach);

        elseif approachSubtype == "penalty-Nitsche"
            approach.gapTolerance = PenetrationTol*h;
            AimFunction = @(Body1,Body2,approach) PenaltyNitscheContactForce(Body1,Body2,approach);
            
        elseif approachSubtype == "Augumented Nitsche"   
            AimFunction = @(Body1,Body2,approach) AugmentedNitscheContactForce(Body1,Body2,approach);

        elseif approachSubtype == "Penalty"
            AimFunction = @(Body1,Body2,approach) PenaltyContactForce(Body1,Body2,approach);
        
        elseif approachSubtype == "Nitsche"
            AimFunction = @(Body1,Body2,approach) NitscheContactForce(Body1,Body2,approach);
          
        elseif approachSubtype == "penalty-Nitsche-jump"
            approach.gapTolerance  = PenetrationTol*h;                        % as penalty-Nitsche
            %% TODO: play with the parameters 
            approach.jumpTolerance = 0.1;                                     % allowed stress jump / max contact pressure
            approach.maxPenalty    = 1e3*max(ContactBody.E,TargetBody.E)/h;   % maximal alpha = 1000
            AimFunction = @(Body1,Body2,approach) PenaltyNitscheContactForceJump(Body1,Body2,approach);
        end            
    else
        warning("Contact is not activated");
        AimFunction = [];
        approachBasis = "None"; 
        approach.Name = "None";
    end  

    approach.Type = approachBasis;   
    approach.AimFunction = AimFunction;
    
    % Activate backtracking algorithm
    if backtrack.meaning 
       backtrack.lambdaList  = [1.0, 0.5, 0.25, 0.125];   
    else
       backtrack.lambdaList = 1;
    end
    
    % for post process
    approach.alpha = alpha;                      
    approach.h     = h;                       
    
    % CasADi handler: 
    if Perturbation == "casadi"
        import casadi.*
        approach.CasadiJacobian = @(Body1,Body2,approach) CasadiJacobian(Body1,Body2, ...
                                      @(Body1,Body2) approach.AimFunction(Body1,Body2,approach));
    end
