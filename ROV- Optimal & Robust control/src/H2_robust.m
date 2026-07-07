function K = H2_robust(A_total,B1_total,B2_total,C2,D22)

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

% LMI definition (Yalmip)
X     = sdpvar(n);
Y     = sdpvar(m,n);
Q     = sdpvar(q,q,'symmetric');
rho   = sdpvar(1);

V11 = A_1*X + X*A_1' + B1_1*Y + Y'*B1_1' + B2_1*B2_1' <= 0;
V12 = A_2*X + X*A_2' + B1_2*Y + Y'*B1_2' + B2_2*B2_2' <= 0;
V13 = A_3*X + X*A_3' + B1_3*Y + Y'*B1_3' + B2_3*B2_3' <= 0;
V14 = A_4*X + X*A_4' + B1_4*Y + Y'*B1_4' + B2_4*B2_4' <= 0;
V2 = ([Q             , (C2*X + D22*Y);
      (C2*X + D22*Y)',  X] ) >= 0;
V3 = trace(Q) <= rho;
V4 = X >= 0;
V5 = Q >= 0;
V6 = rho >= 0;
V  = V11+V12+V13+V14+V2+V3+V4+V5+V6;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,rho,opts);

X_sol   = double(X);
Y_sol   = double(Y);
rho_sol = double(rho);

K = Y_sol * inv(X_sol);

end