function K = LQG_compute(A,B1,B2,Q_root,R_root,W)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%LMI definition (Yalmip)
X      = sdpvar(n,n,'symmetric');
Y      = sdpvar(m,n);
Z      = sdpvar(d,d,'symmetric');

V1 = ([(A*X+B1*Y)+(A*X+B1*Y)', X*Q_root   , Y'*R_root;
        Q_root*X             , -eye(n)    , zeros(n,m);
        R_root*Y             , zeros(m,n) , -eye(m)] ) <= 0;
V2 = ([Z , B2';
       B2, X] ) >= 0;
V3 = X >= 0;
V4 = Z >= 0;
V  = V1+V2+V3+V4;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,trace(Z*W),opts);

X_sol      = double(X);
Y_sol      = double(Y);
Z_sol      = double(Z);

K = Y_sol * inv(X_sol);

end