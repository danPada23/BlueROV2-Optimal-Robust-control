function K = MultiobjectiveR(A,B1,B2,C1,D11,D12,alpha,theta,r)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%LMI definition (Yalmip)
X     = sdpvar(n);
Y     = sdpvar(m,n);
gamma = sdpvar(1);

V1 =( [(A*X + B1*Y)+(A*X + B1*Y)' , B2            , (C1*X + D12*Y)';
       B2'                        , -gamma*eye(d) , D11';
      (C1*X + D12*Y)              , D11           , -gamma*eye(q)] ) <= 0;
V2 = X >= 0;
V3 = gamma >= 0;

V4 = ( 2*alpha*X + (A*X+B1*Y) + (A*X+B1*Y)' ) <= 0;
V5 = ( [-r*X       , (A*X+B1*Y); 
        (A*X+B1*Y)' , -r*X ] ) <= 0;
V6 = ( [((A*X+B1*Y)+(A*X+B1*Y)')*sin(theta), ((A*X+B1*Y)-(A*X+B1*Y)')*cos(theta);
        ((A*X+B1*Y)'-(A*X+B1*Y))*cos(theta), ((A*X+B1*Y)+(A*X+B1*Y)')*sin(theta) ] ) <= 0;

V  = V1+V2+V3+V4+V5+V6;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,gamma,opts);

X_sol = double(X);
Y_sol = double(Y);
gamma_sol = double(gamma);

K = Y_sol * inv(X_sol);

end