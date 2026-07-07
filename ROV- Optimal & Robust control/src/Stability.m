function X_sol = Stability(A)

%Dimensions
n = 12;  

%LMI definition (Yalmip)
X = sdpvar(n,n,'symmetric');
V = ( [-X        , zeros(n,n);
       zeros(n,n), A'*X+X*A] ) <= 0;

opts=sdpsettings;
opts.solver='sedumi';
yalmipdiagnostics=optimize(V,[],opts);

X_sol = double(X);

end