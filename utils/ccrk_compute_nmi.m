function NMI = ccrk_compute_nmi(contingency)
    total = sum(contingency(:));
    joint = contingency / total;
    trueMass = sum(joint, 2);
    predMass = sum(joint, 1);

    mutualInformation = 0;
    [rows, cols] = find(joint > 0);
    for k = 1:numel(rows)
        i = rows(k);
        j = cols(k);
        mutualInformation = mutualInformation + joint(i, j) * ...
            log(joint(i, j) / (trueMass(i) * predMass(j)));
    end

    trueEntropy = -sum(trueMass(trueMass > 0) .* log(trueMass(trueMass > 0)));
    predEntropy = -sum(predMass(predMass > 0) .* log(predMass(predMass > 0)));
    denominator = sqrt(trueEntropy * predEntropy);

    if denominator <= eps
        NMI = double(trueEntropy <= eps && predEntropy <= eps);
    else
        NMI = mutualInformation / denominator;
    end
end

