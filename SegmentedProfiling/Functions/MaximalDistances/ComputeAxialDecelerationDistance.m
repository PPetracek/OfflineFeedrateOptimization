function [distDecel] = ComputeAxialDecelerationDistance(VMax,AMax,JMax)


    if(VMax<= (AMax^2)/JMax)
    
        distDecel = 2*VMax^(3/2)/sqrt(JMax);
    
        %distDecel = (VMax^(3/2))/(sqrt(JMax));
    else % VMax > (AMax^2)/JMax
    
        ta = (VMax-AMax^2/JMax)/AMax;
        distDecel = 2*(AMax^3/JMax^2 + 1.5*AMax^2/JMax*ta +0.5*AMax*(ta^2));
    
        %distDecel = 0.5*VMax*(AMax/JMax + VMax/AMax);    
    end
end