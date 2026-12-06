function w = calwNC(DS)

[ECC, ~,~,~,~] =NC_mIter(DS);  % ECC: NC-based error variance/covariance matrix

if any(isnan(ECC))
    w = NaN(size(DS,2),1);
    
else
    eta = ones(size(DS,2),1);
    w = (eta'*ECC^-1*eta)^-1*ECC^-1*eta;
    
    tempDS = DS;
    idxall = 1:size(DS,2);
    posIdx = idxall;
    while any(w<0)
        posIdx(w<=0) = [];
        negIdx = setdiff(idxall,posIdx);
        if size(posIdx,2) ==1
            w(posIdx) = 1;
            w(negIdx) = 0;
            
            break
        end
        
        tempDS(:,negIdx) = [];
        [ECC, ~] = NC(tempDS);
        if any(isnan(ECC))
            tempw = NaN(size(tempDS,2),1);
        else
            eta = ones(size(tempDS,2),1);
            tempw = (eta'*ECC^-1*eta)^-1*ECC^-1*eta;
        end
        
        w(posIdx) = tempw;
        w(negIdx) = 0;
        if any(isnan(w))
            w = NaN(size(DS,2),1);
            break
        end
        
        posIdx = idxall;
        tempDS = DS;
    end
    
    if any(isnan(w))
        w = NaN(size(DS,2),1);
        
    end
    
end
end

