function [U,S,V] = rsvdFun(Afun,n,k,p,maxiter)
% Afun: function representing matrix product and transpose
% k: target rank
% p: oversampling parameter

%n = size(A,2);
Omega = randn(n,k+p);
%fprintf("Size of Omega: %d x %d\n", size(Omega,1),size(Omega,2)); 

%% Initial iteration

Y = Afun(Omega,'notransp'); 
[Q,~] = qr(Y,0);

%% Subsequent iterations
    for j = 1:maxiter
        Y = Afun(Q,'transp');
        [Q,~]=qr(Y,0);
        Y = Afun(Q,'notransp');
        [Q,~]=qr(Y,0);
    end
    
%% Low rank approximation
    B = Afun(Q,'transp');
    B = B';
    
    [U,S,V] = svd(B,'econ');
    U = Q*U;
    
 %% Compress
    U = U(:,1:k);
    V = V(:,1:k);
    S = S(1:k,1:k);
end