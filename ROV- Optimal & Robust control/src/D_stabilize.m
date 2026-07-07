function K = D_stabilize(A,B1,alpha,theta,r)

%Dimensions
n = 12;  
m = 6;
p = n;
d = 6;
q = 12;

%LMI definition (Yalmip)
X      = sdpvar(n);
Y      = sdpvar(m,n);

V1 = ( 2*alpha*X + (A*X+B1*Y) + (A*X+B1*Y)' ) <= 0;
V2 = ( [-r*X       , (A*X+B1*Y); 
        (A*X+B1*Y)' , -r*X ] ) <= 0;
V3 = ( [((A*X+B1*Y)+(A*X+B1*Y)')*sin(theta), ((A*X+B1*Y)-(A*X+B1*Y)')*cos(theta);
        ((A*X+B1*Y)'-(A*X+B1*Y))*cos(theta), ((A*X+B1*Y)+(A*X+B1*Y)')*sin(theta) ] ) <= 0;
V4 = X >= 0;
V  = V1+V2+V3+V4;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,[],opts);

X_sol      = double(X);
Y_sol      = double(Y);

K = Y_sol * inv(X_sol);

end