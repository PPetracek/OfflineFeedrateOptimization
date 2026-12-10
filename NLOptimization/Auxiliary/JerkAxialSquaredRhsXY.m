function rightHand = JerkAxialSquaredRhsXY(dimension, JMax)
    rightHand = zeros(2*dimension,1);

    for i=1:dimension
        %Positive part 
        rightHand(2*i - 2+1,1) = JMax(1,1);
        rightHand(2*i - 1+1,1) = JMax(1,2);
    end
end