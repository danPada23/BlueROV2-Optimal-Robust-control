function [Ak,Bk,Ck,Dk] = L1_dynamic(A,B1,B2,C3,D31,D32,Cy,Dyw)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

% LMI definition (Yalmip)
X      = sdpvar(n,n,'symmetric');
Y      = sdpvar(n,n,'symmetric');
Ak_hat = sdpvar(n,n);
Bk_hat = sdpvar(n,p);
Ck_hat = sdpvar(m,n);
Dk_hat = sdpvar(m,p);
mu     = sdpvar(1);
Csi    = sdpvar(1);
lambda = 0.01;

V1 = ([(A*Y+B1*Ck_hat)+(A*Y+B1*Ck_hat)'+ lambda*X, Ak_hat'+(A+B1*Dk_hat*Cy) + lambda*eye(n)   , (B2+B1*Dk_hat*Dyw);
        Ak_hat+(A+B1*Dk_hat*Cy)' + lambda*X      , (X*A+Bk_hat*Cy)+(X*A+Bk_hat*Cy)' + lambda*X, (X*B2+Bk_hat*Dyw);
        (B2+B1*Dk_hat*Dyw)'                      , (X*B2+Bk_hat*Dyw)'                         , -mu*eye(d)] ) <= 0;
V2 = ( [lambda*Y         , lambda*eye(n)     , zeros(n,d)          , (C3*Y+D32*Ck_hat)';
        lambda*eye(n)    , lambda*X          , zeros(n,d)          , (C3+D32*Dk_hat*Cy)';
        zeros(d,n)       , zeros(d,n)        , (Csi-mu)*eye(d)     , (D31+D32*Dk_hat*Dyw)'
        (C3*Y+D32*Ck_hat), (C3+D32*Dk_hat*Cy), (D31+D32*Dk_hat*Dyw), Csi*eye(q)] ) >= 0;
V3 = X >= 0;
V4 = Y >= 0;
V5 = mu >= 0;
V6 = Csi >= 0;
V  = V1+V2+V3+V4+V5+V6;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,Csi,opts);

X_sol   = double(X);
Y_sol   = double(Y);
mu_sol  = double(mu);
Csi_sol = double(Csi);

Ak_hat_sol = double(Ak_hat);
Bk_hat_sol = double(Bk_hat);
Ck_hat_sol = double(Ck_hat);
Dk_hat_sol = double(Dk_hat);

%Get the matrices for dynamic feedback
[N,MT] = lu(eye(n) - X_sol * Y_sol);

Dk = Dk_hat_sol;
Ck = (Ck_hat_sol - Dk*Cy*Y_sol)*inv(MT);
Bk = inv(N)*(Bk_hat_sol - X_sol*B1*Dk);
Ak = inv(N)*(Ak_hat_sol-(N*Bk*Cy*Y_sol+X_sol*B1*Ck*MT+X_sol*(A+B1*Dk*Cy)*Y_sol))*inv(MT);

end