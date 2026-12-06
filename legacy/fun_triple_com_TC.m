function [DSc, w,noData] = fun_triple_com_TC(ds_mtx,minObs)

warning('off','all')

benchIdx = 1; 

% Possible 4 cases for signs of R12, R13, R23, in sequence. Here '+' = 1, '-' = -1
corrCase = [...
    [1,1,1];...Case1 R12:+, R13:+, R23:+
    [-1,-1,1];...Case2 R12:-, R13:-, R23:+
    [-1,1,-1];...Case3 R12:-, R13:+, R23:-
    [1,-1,-1];...Case4 R12:+, R13:-, R23:-
    ];

% possible signs of DS1, DS2 and DS3 for each case
signMtx_all = [...
    [1,1,1];[-1,-1,-1];... for Case1 => all plus signs or all minus signs, we can select one of two according to the sign of benchmark product
    [1,-1,-1];[-1,1,1];... for Case2 +,-,- or -,+,+
    [1,-1,1];[-1,1,-1];... for Case3...
    [1,1,-1];[-1,-1,1];... for Case4...
    ];


[any_nan_rows, ~] = find(isnan(ds_mtx));
ds_mtx(any_nan_rows,:) = NaN;

DS1 = ds_mtx(:,1); 
DS2 = ds_mtx(:,2); 
DS3 = ds_mtx(:,3);

noData = sum(~isnan(DS1));
if noData < minObs
    DSc = nan(size(DS1));
    w = NaN(3,1);    
    return
end

DS2 = norSM(DS2,DS1);
DS3 = norSM(DS3,DS1);

DS = [DS1, DS2, DS3];
[any_nan_row,~] = find(isnan(DS));
DS(any_nan_row,:) = [];

[~, rho2_ETC] = ETC(DS);

if any(rho2_ETC<0) || any(abs(rho2_ETC)>1)% unreliable TC estimation % unreliable TC estimation
    w1 = nan;
    w2 = nan;
    w3 = nan;
    
else   
    R12 = corr(DS1, DS2,'rows','pairwise');
    R13 = corr(DS1, DS3,'rows','pairwise');
    R23 = corr(DS2, DS3,'rows','pairwise');
    
    % determining signs of DS1, DS2 and DS3 according to the cases and the
    % sign of benchmark product
    try
        benchDS = eval(['DS',num2str(benchIdx)]); % benchmark SM product: SMAP or ASCAT according to LC = shrubland or not
        benchSign = 1;
        interSigns = [sign(R12),sign(R13),sign(R23)]; % signs of R12, R13, R23
        [~, rr] = ismember(interSigns, corrCase,'rows'); % find the case 1:4
        
        signMtx = signMtx_all(2*rr-1:2*rr,:); % sign matrix for the selected case
        [~, rr] = ismember(benchSign,  signMtx(:,benchIdx),'rows');
        sign1 = signMtx(rr,1); % sign for DS1: SMAP
        sign2 = signMtx(rr,2); % sign for DS2: SMOS
        sign3 = signMtx(rr,3); % sign for DS3: ASCAT
        
    catch
        DSc = nan(size(DS1));
        w = NaN(3,1);
        return
        
    end
    
    S1 = nanstd(DS1);
    S2 = nanstd(DS2);
    S3 = nanstd(DS3);
    
    R1R = sign1*sqrt(rho2_ETC(1));
    R2R = sign2*sqrt(rho2_ETC(2));
    R3R = sign3*sqrt(rho2_ETC(3));
    
    % Calculating weights
    A = (R12*R2R-R1R+R13*R3R+R23*R23*R1R-R12*R23*R3R-R13*R23*R2R)*S2*S3;
    B = (R12*R1R-R2R+R23*R3R+R13*R13*R2R-R12*R13*R3R-R13*R23*R1R)*S1*S3;
    C = (R13*R1R-R3R+R23*R2R+R12*R12*R3R-R12*R13*R2R-R12*R23*R1R)*S1*S2;
    
    w1 = A/(A+B+C);
    w2 = B/(A+B+C);
    w3 = C/(A+B+C);    
    if w1>=0 && w2<0 && w3<0
        w1 = 1; w2 = 0; w3 = 0;
        
    elseif w2>=0 && w1<0 && w3<0
        w1 = 0; w2 = 1; w3 = 0;      
        
    elseif w3>=0 && w1<0 && w2<0
        w1 = 0; w2 = 0; w3 = 1;        
                
    elseif w1>=0 && w3>=0 && w2<0
        w2 = 0;
        R12 = corr(DS1, DS3,'rows','pairwise');
        %         R1R1 = rho_ETC(1);
        %         R2R2 = rho_ETC(3);
        R1R1 = sign1*sqrt(rho2_ETC(1));
        R2R2 = sign3*sqrt(rho2_ETC(3));
        w1 = S2*(R1R1-R12*R2R2)/(S1*(R2R2-R12*R1R1)+S2*(R1R1-R12*R2R2));
        if w1 >1; w1=1; elseif w1<0; w1=0; end % convex is out of boundary
        w3 = 1-w1;
        
    elseif w1>=0 && w2>=0 && w3<0
        w3 = 0;
        R12 = corr(DS1, DS2,'rows','pairwise');
        %         R1R1 = rho_ETC(1);
        %         R2R2 = rho_ETC(2);
        R1R1 = sign1*sqrt(rho2_ETC(1));
        R2R2 = sign2*sqrt(rho2_ETC(2));
        w1 = S2*(R1R1-R12*R2R2)/(S1*(R2R2-R12*R1R1)+S2*(R1R1-R12*R2R2));
        if w1 >1; w1=1; elseif w1<0; w1=0; end % convex is out of boundary
        w2 = 1-w1;
        
    elseif w2>=0 && w3>=0 && w1<0
        w1 = 0;
        R12 = corr(DS2, DS3,'rows','pairwise');
        %         R1R1 = rho_ETC(2);
        %         R2R2 = rho_ETC(3);
        R1R1 = sign2*sqrt(rho2_ETC(2));
        R2R2 = sign3*sqrt(rho2_ETC(3));
        w2 = S2*(R1R1-R12*R2R2)/(S1*(R2R2-R12*R1R1)+S2*(R1R1-R12*R2R2));
        if w2 >1; w2=1; elseif w2<0; w2=0; end % convex is out of boundary
        w3 = 1-w2;
        
    end
end

w = [w1;w2;w3];
DSc = w1*DS1+w2*DS2+w3*DS3;

end


function SMnor = norSM(SMraw,SMRef)

% Normalizing raw SM

mean_ref = nanmean(SMRef); % mean of ref SM
std_ref = nanstd(SMRef); % std of ref SM

mean_raw = nanmean(SMraw);
std_raw = nanstd(SMraw);

SMnor = (SMraw-mean_raw)*(std_ref/std_raw)+mean_ref;

end