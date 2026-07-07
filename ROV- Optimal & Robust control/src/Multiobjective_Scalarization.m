function K = Multiobjective_Scalarization(A,B1,B2,C1,D11,D12,C2,D22,a,b)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%LMI definition (Yalmip)
X     = sdpvar(n);
Y     = sdpvar(m,n);
Q     = sdpvar(q,q,'symmetric');
gamma = sdpvar(1);
rho   = sdpvar(1);

V1 =( [(A*X + B1*Y)+(A*X + B1*Y)' , B2            , (C1*X + D12*Y)';
       B2'                        , -gamma*eye(d) , D11';
      (C1*X + D12*Y)              , D11           , -gamma*eye(q)] ) <= 0;
V2 = X >= 0;
V3 = gamma >= 0;

V4 = A*X + X*A' + B1*Y + Y'*B1' + B2*B2' <= 0;
V5 = ([Q              , (C2*X + D22*Y);
      (C2*X + D22*Y)',  X] ) >= 0;
V6 = trace(Q) <= rho;
V7 = Q >= 0;
V8 = rho >= 0;

V  = V1+V2+V3+V4+V5+V6+V7+V8;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,a*gamma+b*rho,opts);

X_sol = double(X);
Y_sol = double(Y);
gamma_sol = double(gamma);
rho_rol   = double(rho);

K = Y_sol * inv(X_sol);

end