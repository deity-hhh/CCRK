function assignment = ccrk_hungarian_max(weights)
    cost = max(weights(:)) - weights;
    n = size(cost, 1);
    rowPotential = zeros(n + 1, 1);
    colPotential = zeros(n + 1, 1);
    matchedRow = zeros(n + 1, 1);
    predecessor = zeros(n + 1, 1);

    for row = 1:n
        matchedRow(1) = row;
        currentCol = 1;
        minReducedCost = inf(n + 1, 1);
        used = false(n + 1, 1);

        while true
            used(currentCol) = true;
            currentRow = matchedRow(currentCol);
            delta = inf;
            nextCol = 0;

            for col = 2:(n + 1)
                if ~used(col)
                    reducedCost = cost(currentRow, col - 1) - ...
                        rowPotential(currentRow + 1) - colPotential(col);
                    if reducedCost < minReducedCost(col)
                        minReducedCost(col) = reducedCost;
                        predecessor(col) = currentCol;
                    end
                    if minReducedCost(col) < delta
                        delta = minReducedCost(col);
                        nextCol = col;
                    end
                end
            end

            for col = 1:(n + 1)
                if used(col)
                    rowPotential(matchedRow(col) + 1) = ...
                        rowPotential(matchedRow(col) + 1) + delta;
                    colPotential(col) = colPotential(col) - delta;
                else
                    minReducedCost(col) = minReducedCost(col) - delta;
                end
            end

            currentCol = nextCol;
            if matchedRow(currentCol) == 0
                break;
            end
        end

        while true
            previousCol = predecessor(currentCol);
            matchedRow(currentCol) = matchedRow(previousCol);
            currentCol = previousCol;
            if currentCol == 1
                break;
            end
        end
    end

    assignment = zeros(n, 1);
    for col = 2:(n + 1)
        if matchedRow(col) > 0
            assignment(matchedRow(col)) = col - 1;
        end
    end
end
