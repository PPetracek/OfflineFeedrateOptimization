function stop = stopAfterTime(x, optimValues, state, maxTime)
    persistent tStart

    stop = false;
    switch state
        case 'init'
            tStart = tic;
        case 'iter'
            if toc(tStart) > maxTime
                stop = true;
            end
    end
end

