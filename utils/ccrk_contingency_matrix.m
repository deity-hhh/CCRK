function contingency = ccrk_contingency_matrix(yTrue, yPred)
    [~, ~, trueIndex] = unique(yTrue, 'sorted');
    [~, ~, predIndex] = unique(yPred, 'sorted');
    contingency = accumarray([trueIndex, predIndex], 1, ...
        [max(trueIndex), max(predIndex)], @sum, 0);
end

