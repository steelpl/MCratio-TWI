function [ECC_NC, r2_NC,rhoT,rhoE,covEbar] = NC_mIter(X)

thrCR = 0.01; % threshold for CR of thetaBar
noIni = 10; % number of initializations
noIter = 30; % number of iterations to stop
maxIter = 1000;

% Removing rows having nan
[nanRow,~] = find(isnan(X)); X(nanRow,:) = [];

[~,N] = size(X);
if N<2
    error('Error: number of datasets should be more than 2');
    
end

% Xbar and lag-1 Xbar
Xbar = mean(X,2);
XbarL = Xbar; XbarL(1:end-1) = Xbar(2:end);

% lag-1 autocorrelation of X
Qm = cov(X);
Q = diag(Qm);
rhoi = NaN(N,1);
for i = 1:N
    Xi = X(:,i);
    XL = Xi; XL(1:end-1) = Xi(2:end);
    rhoi(i,1) = corr(Xi,XL,'rows','pairwise');
    
end

% Calculating knowns: variance of Xbar and lag-1 autocovaraince of Xbar
varXbar = var(Xbar);
covXbar = cov(Xbar,XbarL);
covXbar = covXbar(1,2);

% Eligible boundaries of thetaBar and covEbar
v1 = sqrt(varXbar); % upper boundary of the eligible range of "thetaBar"
sgn = sign(covXbar);
UB_covEbar = v1^2-sgn*covXbar; % upper boundary of covEbar
LB_covEbar = -sgn*covXbar; % lower boundary of covEbar

% Successive subsititutions with multiple initializations
rhoTAll = [];
theta2All = [];
rhoEAll = [];
thetaBarAll = [];
covEbarAll = [];

errVar_NCAll = [];
r2_NCAll = [];

kk=0; i=1;
while kk<noIni % loop for obtaining the min number of solutions
    covEbar0 = (UB_covEbar-LB_covEbar).*rand(1,1) + LB_covEbar; % initialization of covEbar
    v2 = sqrt(abs(covXbar+covEbar0));
    thetaBar0 = (v1-v2).*rand(1,1) + v2; % initialization of thetaBar
    
    CR=1; k =1;
    thetaBars = []; covEbars = [];
    while CR>thrCR % loop for finding a solution
        [rhoT,theta2,rhoE,thetaBar,covEbar,v2] = fm(thetaBar0,covEbar0,X);
        errVar_NC = (Q - theta2); % Error variances
        r2_NC = theta2./Q; % Squared data-truth R
        
        if v2>v1  || isnan(v2) || any(errVar_NC<0) || any(r2_NC>1) || any(r2_NC<0)% checking eligibility
            thetaBar =NaN;
            rhoT =NaN;
            theta2 = NaN(N,1);
            rhoE= NaN(N,1);
            covEbar =NaN;
            
            errVar_NC = NaN(N,1);
            r2_NC = NaN(N,1);
            break
            
        end
        
        CR = abs((thetaBar-thetaBar0)/thetaBar); % change rate (CR) of "thetaBar"
        if CR<=thrCR && thetaBar <=v1 && thetaBar >=v2 % stopping criteria
            [rhoT,theta2,rhoE,~,covEbar,~] = fm(thetaBar,covEbar,X);
            
            errVar_NC = (Q - theta2);
            r2_NC = theta2./Q;
            
            break
            
        else
            thetaBar =(v1-v2).*rand(1,1) + v2;
            [~,~,~,thetaBar1,~,~] = fm(thetaBar,covEbar,X);
            CR = abs((thetaBar1-thetaBar)/thetaBar1); % change rate of newly generated "thetaBar"
            if isnan(CR)
                break
                
            end            
            
        end
        thetaBars = [thetaBars;thetaBar]; % saving thetaBar for considering oscillation
        covEbars = [covEbars;covEbar]; % saving covEbar for considering oscillation
        
        thetaBar0 = thetaBar; % updating "thetaBar0" for next iteration
        covEbar0 = covEbar; % updating "covEbar0" for next iteration
        
        if k>noIter % oscillating data
            thetaBar = thetaBars(end-1,1);
            covEbar = covEbars(end-1,1);
            [rhoT,theta2,rhoE,~,covEbar,~] = fm(thetaBar,covEbar,X);
            
            errVar_NC = (Q - theta2); % Error variances
            r2_NC = theta2./Q; % Squared data-truth R
            
            break
            
        end
        k = k+1;
        
    end
    
    if ~isnan(rhoT)
        rhoTAll = [rhoTAll,rhoT];
        theta2All = [theta2All,theta2];
        rhoEAll = [rhoEAll,rhoE];
        thetaBarAll = [thetaBarAll,thetaBar];
        covEbarAll = [covEbarAll,covEbar];
        
        errVar_NCAll = [errVar_NCAll,errVar_NC];
        r2_NCAll = [r2_NCAll,r2_NC];
        
        kk=kk+1;
    end
    
    i = i+1;
    if i>maxIter
        ECC_NC = NaN(N);
        r2_NC = NaN(N,1);
        rhoT = NaN;
        rhoE = NaN(N,1);
        covEbar = NaN;
        return
        
    end
    
end

% Ageraging the results
errVar_NC=mean(errVar_NCAll,2);
r2_NC=mean(r2_NCAll,2);

rhoT=mean(rhoTAll,2);
theta2=mean(theta2All,2);
rhoE=mean(rhoEAll,2);
covEbar=mean(covEbarAll,2);

% Error covaricance matrix
ECC_NC = ECCmtx(N,Qm,theta2,errVar_NC);

end

function [rhoT,theta2,rhoE,thetaBar,covEbar,v2] = fm(thetaBar0,covEbar,X)

[~,N] = size(X);

Xbar = mean(X,2);
XbarL = Xbar; XbarL(1:end-1) = Xbar(2:end);

varXbar = var(Xbar);
covXbar = cov(Xbar,XbarL);
covXbar = covXbar(1,2);
varX = var(X)';

rhoi = NaN(N,1);  % data autocorrelation
for i = 1:N
    Xi = X(:,i);
    XL = Xi; XL(1:end-1) = Xi(2:end);
    rhoi(i,1) = corr(Xi,XL,'rows','pairwise');
    
end

rhoE = NaN(N,1); % error autocorrelation
for i = 1:N
    Xi = X(:,i);
    XL = Xi; XL(1:end-1) = Xi(2:end);
    
    temp = (cov(Xi,XL)-cov(Xi,XbarL)-cov(XL,Xbar)+cov(Xbar,XbarL)+covEbar)./...
        (var(Xi)-2*cov(Xi,Xbar)+2*varXbar-thetaBar0^2);
    rhoE(i,1) = temp(1,2);
    
end
rhoT = (covXbar+covEbar)/thetaBar0^2; % truth autocorrelation
theta2 = ((varX.*(rhoi-rhoE))./(rhoT-rhoE)); % squared theta

thetaBar = mean(sqrt(theta2));% updated "thetaBar"
covEbar = sum((varX-theta2).*rhoE)/N^2; % updated "covEbar"
v2 = sqrt(abs(covXbar+covEbar)); % updating "v2" with updated "covEbar"

if abs(rhoT)> 1 || any(theta2<0) || any(abs(rhoE)>1)
    rhoT = NaN;
    theta2 = NaN(N,1);
    rhoE = NaN(N,1);
    thetaBar = NaN;
    covEbar = NaN;
    v2 = NaN;
    return
    
end

end

function ECC = ECCmtx(N,Qm,theta2,errVar) % error covariance matrix

ECC = zeros(N);
c = nchoosek(1:N,2);

for i = 1:size(c,1)
    id1 = c(i,1); id2 = c(i,2);
    ECC(id1,id2) = (Qm(id1,id2)-sqrt(theta2(id1))*sqrt(theta2(id2)));
end
ECC = (ECC+ECC') - eye(size(ECC,1)).*diag(ECC); % flipping
ECC = ECC - diag(diag(ECC)) + diag(errVar); %plugging in diagonal components

end