function K = LQ_compute(A,B1,Q_root,R_root,x0)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%LMI definition (Yalmip)
X      = sdpvar(n);
Y      = sdpvar(m,n);
gamma  = sdpvar(1);

V1 = ([(A*X+B1*Y)+(A*X+B1*Y)', X*Q_root   , Y'*R_root;
        Q_root*X             , -eye(n)    , zeros(n,m);
        R_root*Y             , zeros(m,n) , -eye(m)] ) <= 0;
V2 = ([gamma, x0';
       x0   , X] ) >= 0;
V3 = X >= 0;
V4 = gamma >= 0;
V  = V1+V2+V3+V4;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,gamma,opts);

X_sol      = double(X);
Y_sol      = double(Y);
gamma_sol  = double(gamma);

K = Y_sol * inv(X_sol);

end