function K = L1_compute(A,B1,B2,C3,D31,D32)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%LMI definition (Yalmip)
X      = sdpvar(n);
Y      = sdpvar(m,n);
mu     = sdpvar(1);
Csi    = sdpvar(1);
lambda = 1;

V1 = ( [(A*X + B1*Y)+(A*X + B1*Y)' + lambda*X, B2;
         B2'                                 , -mu*eye(d)] ) <= 0;
V2 = ( [lambda*X      , zeros(n,d)       , (C3*X + D32*Y)';
        zeros(d,n)    , (Csi - mu)*eye(d), D31';
        (C3*X + D32*Y), D31              , Csi*eye(q)]) >=0;
V3 = X >= 0;
V4 = mu >= 0;
V5 = Csi >= 0;
V  = V1+V2+V3+V4+V5;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,Csi,opts);

X_sol   = double(X);
Y_sol   = double(Y);
mu_sol  = double(mu);
Csi_sol = double(Csi);

K = Y_sol * inv(X_sol);

end