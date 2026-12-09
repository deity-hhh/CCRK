function ARI = ccrk_compute_ari(contingency)
    pairCount = @(x) x .* (x - 1) / 2;
    total = sum(contingency(:));
    totalPairs = pairCount(total);

    index = sum(pairCount(contingency(:)));
    truePairs = sum(pairCount(sum(contingency, 2)));
    predPairs = sum(pairCount(sum(contingency, 1)));

    if totalPairs <= 0
        ARI = 1;
        return;
    end

    expectedIndex = truePairs * predPairs / totalPairs;
    maxIndex = 0.5 * (truePairs + predPairs);
    denominator = maxIndex - expectedIndex;

    if abs(denominator) <= eps
        ARI = double(abs(index - maxIndex) <= eps);
    else
        ARI = (index - expectedIndex) / denominator;
    end
end

