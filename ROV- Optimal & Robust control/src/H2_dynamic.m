function [Ak,Bk,Ck,Dk] = H2_dynamic(A,B1,B2,C2,D22,Cy,Dyw)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

% LMI definition (Yalmip)
X      = sdpvar(n,n,'symmetric');
Y      = sdpvar(n,n,'symmetric');
Q      = sdpvar(q,q,'symmetric');
Ak_hat = sdpvar(n,n);
Bk_hat = sdpvar(n,p);
Ck_hat = sdpvar(m,n);
Dk_hat = sdpvar(m,p);
rho    = sdpvar(1);

V1 = ([(A*Y+B1*Ck_hat)+(A*Y+B1*Ck_hat)', Ak_hat'+(A+B1*Dk_hat*Cy)        , (B2+B1*Dk_hat*Dyw);
        Ak_hat+(A+B1*Dk_hat*Cy)'       , (X*A+Bk_hat*Cy)+(X*A+Bk_hat*Cy)', (X*B2+Bk_hat*Dyw);
        (B2+B1*Dk_hat*Dyw)'            , (X*B2+Bk_hat*Dyw)'              , -eye(d)] ) <= 0;
V2 = ( [ Q                  , (C2*Y+D22*Ck_hat), (C2+D22*Dk_hat*Cy);
         (C2*Y+D22*Ck_hat)' , Y                , eye(n)
         (C2+D22*Dk_hat*Cy)', eye(n)           , X ] ) >= 0;
V3 = trace(Q) <= rho;
V4 = X >= 0;
V5 = Y >= 0;
V6 = Q >= 0;
V7 = rho >= 0;
V  = V1+V2+V3+V4+V5+V6+V7;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,rho,opts);

X_sol   = double(X);
Y_sol   = double(Y);
Q_sol   = double(Q);
rho_sol = double(rho);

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