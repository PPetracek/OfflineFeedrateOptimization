function [Pos,Feed,Acc,Jerk] = FagorDataPreprocess(Data, Ts)
%FAGORDATAPREPROCESS Compute Positions, Feed, Acc and jerk from the FAGOR
%interpolator output.
%  The data is expected to be a matrix with the following columns:
%  PosX,PosY,FeedX,FeedY 
%% IMPLEMENTATION:
    
    Pos = Data(:,1:2);

    % Remove initial waiting stage, if any.
    firstRow = Pos(1,:);
    while Pos(2,:) == firstRow
        Pos=Pos(2:end,:);
    end

    [Feed, Acc, Jerk] = GetCentralDifferences(transpose(Pos), Ts);

    FeedArclength = sqrt(sum(Feed.^2,1));
    % Find latest sample where feed is larger than 2mm/min
    [I_last_larger] = find(fliplr(FeedArclength)>(0.002*1000/60),1,"first");

    I_last_larger = size(Pos,1)-I_last_larger+1;

    Pos = Pos(1:I_last_larger,:);
    Feed = Feed(:,1:I_last_larger);
    Acc = Acc(:,1:I_last_larger);
    Jerk = Jerk(:,1:I_last_larger);

    
    Feed = transpose(Feed);
    Acc = transpose(Acc);
    Jerk = transpose(Jerk);
end

