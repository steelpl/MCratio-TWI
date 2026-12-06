function [ECC_NC, r2_NC] = NC(X) % simple method

% removing rows having nan
[any_nan_row,~] = find(isnan(X)); X(any_nan_row,:) = [];
[L,N] = size(X);

if N<=5
    f_int= @(x) 0.394 + 0.0154*x(2) + 0.476/x(1);
    f_slp = @(x) (x(2) - 1.104)/(6.683 + x(2) - x(3));
    
else
    f_int= @(x) 0.502 + 0.455/x(1) + 0.329*x(3)/(x(2) - 2.984);
    f_slp = @(x) 0.499 + 7.345*x(3)/x(1) + -6.158/(10.273 + x(2)^2);
    
end

% Simple form with only N:x(2) by Eureqa
% f_int= @(x) 0.501 + -1.037/(9.296 + x(2)^2);
% f_slp = @(x) 0.496 + 6.574/(-12.451 - x(2)^2);

% Complex form with L:x(1) and N:x(2) by Eureqa
% f_int =@(x) 0.501 + (x(3) - 0.692)/(6.169 + x(2)^2);
% f_slp = @(x) 0.500 + -1.923/x(1) + -14.876/(28.260 + 2.386*x(2)^2);

% Bias correction paramentes: intercept and slope
% int = f_int([L;N]); % intercept
% slp = f_slp([L;N]); % slope

% f = @(p,N)p(2)*(1-exp(-N./p(1)))+p(3);

% pint = [3.022;0.164;0.336];
% pslp = [4.906; 0.489; 0];

% int = f(pint,N);
% slp = f(pslp,N);

% Covariance matrix of X
Qm = cov(X);
Q = diag(Qm);

% ECC matrix using S and initial conditions
ECC0_all = NaN(N,N,N);
for i = 1:N
    refID = i;
    others = setdiff(1:N,i);
    XR = X(:,refID);
    
    D = []; %Eq.(3)
    for j = others
        Xi = X(:,j);
        D = [D,Xi-XR];
        
    end
    S = cov(D); %Eq.(4)
            
    Ri = S;
    
    k = 1;
    R = NaN(N,N); % ECC matrix using Xi as reference
    for j=others
        R(others,j) = Ri(:,k);
        k = k+1;
    end
    
    ECC0_all(:,:,i) = R;
    
end
ECC0 = nanmean(ECC0_all,3);

% initial estimation
errVar0 = diag(ECC0);
theta20 = Q - errVar0;
r20 = theta20./Q;

x3 = mean(r20);
int = f_int([L;N;x3]); % intercept
slp = f_slp([L;N;x3]); % slope

% bias correction of r2 by slope and intercept
r2_NC = slp*r20+int;
theta2 = r2_NC.*Q;
errVar_NC = Q - theta2;

if any(errVar_NC<0 | r2_NC>1| theta2<0) % unreliable estimation
    ECC_NC = NaN(N);
    r2_NC = NaN(N,1);
    return
    
else
    % Error covariance matrix
    ECC_NC = zeros(N);
    c = nchoosek(1:N,2);
    
    for i = 1:size(c,1)
        id1 = c(i,1); id2 = c(i,2);
        ECC_NC(id1,id2) = (Qm(id1,id2)-sqrt(theta2(id1))*sqrt(theta2(id2)));
    end
    ECC_NC = (ECC_NC+ECC_NC') - eye(N).*diag(ECC_NC); % flipping
    ECC_NC = ECC_NC - diag(diag(ECC_NC)) + diag(errVar_NC); %plugging in diagonal components
    
end

end