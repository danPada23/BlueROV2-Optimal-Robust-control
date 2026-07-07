function K = H_infinity_robust(C1,D11,D12,A_total,B1_total,B2_total)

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
X     = sdpvar(n);
Y     = sdpvar(m,n);
gamma = sdpvar(1);

V11 =( [(A_1*X + B1_1*Y)+(A_1*X + B1_1*Y)', B2_1          , (C1*X + D12*Y)';
        B2_1'                             , -gamma*eye(d) , D11';
        (C1*X + D12*Y)                    , D11           , -gamma*eye(q)] ) <= 0;
V22 =( [(A_2*X + B1_2*Y)+(A_2*X + B1_2*Y)', B2_2          , (C1*X + D12*Y)';
        B2_2'                             , -gamma*eye(d) , D11';
        (C1*X + D12*Y)                    , D11           , -gamma*eye(q)] ) <= 0;
V33 =( [(A_3*X + B1_3*Y)+(A_3*X + B1_3*Y)', B2_3          , (C1*X + D12*Y)';
        B2_3'                             , -gamma*eye(d) , D11';
        (C1*X + D12*Y)                    , D11           , -gamma*eye(q)] ) <= 0;
V44 =( [(A_4*X + B1_4*Y)+(A_4*X + B1_4*Y)', B2_4          , (C1*X + D12*Y)';
        B2_4'                             , -gamma*eye(d) , D11';
        (C1*X + D12*Y)                    , D11           , -gamma*eye(q)] ) <= 0;
V2 = X >= 0;
V3 = gamma >= 0;
V  = V11+V22+V33+V44+V2+V3;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,gamma,opts);

X_sol = double(X);
Y_sol = double(Y);
gamma_sol = double(gamma);

K = Y_sol * inv(X_sol);

end