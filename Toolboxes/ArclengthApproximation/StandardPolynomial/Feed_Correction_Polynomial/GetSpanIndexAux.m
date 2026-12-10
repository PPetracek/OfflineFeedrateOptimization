function index = GetSpanIndexAux(value, span, leftIndex, rightIndex)
    if(rightIndex == (leftIndex+1))
     index = leftIndex;
     return;
    else
        middleIndex = leftIndex + round((rightIndex-leftIndex)/2);
        if(value < span(middleIndex))
           index = GetSpanIndexAux(value, span, leftIndex, middleIndex);
        else
            index = GetSpanIndexAux(value, span, middleIndex, rightIndex);
        end
    end

end