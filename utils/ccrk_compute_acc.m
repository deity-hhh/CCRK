function ACC = ccrk_compute_acc(contingency)
    numTrue = size(contingency, 1);
    numPred = size(contingency, 2);
    order = max(numTrue, numPred);
    weights = zeros(order, order);
    weights(1:numTrue, 1:numPred) = contingency;

    assignment = ccrk_hungarian_max(weights);
    matched = 0;
    for i = 1:order
        matched = matched + weights(i, assignment(i));
    end
    ACC = matched / sum(contingency(:));
end

