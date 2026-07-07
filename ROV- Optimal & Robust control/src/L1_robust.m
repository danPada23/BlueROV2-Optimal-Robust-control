function K = L1_robust(A_total,B1_total,B2_total,C3,D31,D32)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%Extract matrices
A_1 = A_total.A_1;
A_2 = A_total.A_2;
A_3 = A_total.A_3;
A_4 = A_total.A_4;

B1_1 = B1_total.B1_1;
B1_2 = B1_total.B1_2;
B1_3 = B1_total.B1_3;
B1_4 = B1_total.B1_4;

B2_1 = B2_total.B2_1;
B2_2 = B2_total.B2_2;
B2_3 = B2_total.B2_3;
B2_4 = B2_total.B2_4;

%LMI definition (Yalmip)
X      = sdpvar(n);
Y      = sdpvar(m,n);
mu     = sdpvar(1);
Csi    = sdpvar(1);
lambda = 1;

V11 = ( [(A_1*X + B1_1*Y)+(A_1*X + B1_1*Y)' + lambda*X, B2_1;
         B2_1'                                        , -mu*eye(d)] ) <= 0;
V12 = ( [(A_2*X + B1_2*Y)+(A_2*X + B1_2*Y)' + lambda*X, B2_2;
         B2_2'                                        , -mu*eye(d)] ) <= 0;
V13 = ( [(A_3*X + B1_3*Y)+(A_3*X + B1_3*Y)' + lambda*X, B2_3;
         B2_3'                                        , -mu*eye(d)] ) <= 0;
V14 = ( [(A_4*X + B1_4*Y)+(A_4*X + B1_4*Y)' + lambda*X, B2_4;
         B2_4'                                        , -mu*eye(d)] ) <= 0;
V2 = ( [lambda*X      , zeros(n,d)       , (C3*X + D32*Y)';
        zeros(d,n)    , (Csi - mu)*eye(d), D31';
        (C3*X + D32*Y), D31              , Csi*eye(q)]) >=0;
V3 = X >= 0;
V4 = mu >= 0;
V5 = Csi >= 0;
V  = V11+V12+V13+V14+V2+V3+V4+V5;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,Csi,opts);

X_sol   = double(X);
Y_sol   = double(Y);
mu_sol  = double(mu);
Csi_sol = double(Csi);

K = Y_sol * inv(X_sol);

end