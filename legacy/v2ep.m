function ep = v2ep(raw)

try
    raw = naninterp(raw); % Gap-filling by simple linear interpolation
catch
end

IDX = find(~isnan(raw) == 1);

tempDS = NaN(size(raw));
raw(isnan(raw)) = [];

try    
    % format long g
    
    [f,x] = ecdf(raw);
    
    % plot(x,f)
    
    ep = NaN(size(raw));
    for i = 1:size(raw,1)
        
        xq = raw(i,1);
        if ~isnan(xq) == 1
            [~, I] = min(abs(x-xq));
            
            fq = f(I,1);
            
            fq = 1-fq;
            
            ep(i,1) = fq;
        end
        
    end
    
    tempDS(IDX,1) = ep;
    
    ep = tempDS;
    
catch
    ep = NaN(size(tempDS));
    
end

end