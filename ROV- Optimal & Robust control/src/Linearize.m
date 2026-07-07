function [A,B1,B2,C,D,OutLinmod] = Linearize(xeq,ueq,weq)

%Build the augmented input vector for linmod function (u+w)
u_aug = [ueq;weq];

%Load the model
model = 'FullCarModel7DOF_linmod';
load_system(model);

%Apply linmod function
OutLinmod = linmod(model,xeq,u_aug); %Continuous time

%Close the model
save_system(model);
close_system(model);

%Return the correct matrices
A = OutLinmod.a;
C = OutLinmod.c;
D = OutLinmod.d;

%Separate matrix B1 and B2
n = length(xeq);
m = length(ueq);
d = length(weq);

B  = OutLinmod.b;
B1 = [];
B2 = [];

for i=1:n
    for j=1:(m+d)
        if j<= m 
            B1(i,j)=B(i,j);
        else
            B2(i,j-m)=B(i,j);
        end
    end
end


end