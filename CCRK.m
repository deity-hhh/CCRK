function [pred,times] = CCRK(E,c,seed,tol,maxit,replicates,kmeansMaxit)
    totalClock = tic;
    s = size(E,1);

    buildClock = tic;
    [S_tilde,G] = build_small_kernels(E);
    buildTime = toc(buildClock);

    % Spectral embedding
    eigClock = tic;
    Afun = @(X) shifted_kernel_matvec(X,S_tilde,G);
    rng(seed,'twister');
    opts = struct('issym',true,'isreal',true, ...
        'tol',tol,'maxit',maxit, ...
        'p',min(s,max(2*c+1,24)), ...
        'v0',randn(s,1));

    [H,Lambda,flag] = eigs(Afun,s,c,'la',opts);
    assert(flag == 0, 'Spectral eigensolver did not converge.');
    assert(isreal(H) && isreal(Lambda) && ...
        all(isfinite(H(:))) && all(isfinite(Lambda(:))), ...
        'Invalid spectral embedding.');
    [ev,idx] = sort(diag(Lambda),'descend');
    H = H(:,idx);

    eigTime = toc(eigClock);

    if ev(end) <= max(1e-12,1e-10*max(abs(ev)))
        warning('CCRK:LowRank', ...
            'The embedding contains near-zero eigenvalues.');
    end

    % Discretization
    kmeansClock = tic;
    rowNorm = sqrt(sum(H.^2,2));
    rowNorm(rowNorm < eps) = 1;
    H_bar = bsxfun(@rdivide,H,rowNorm);
    clear H;
    rng(seed,'twister');
    pred = kmeans(H_bar,c,'Replicates',replicates,'MaxIter',kmeansMaxit, ...
        'EmptyAction','singleton','Display','off');
    kmeansTime = toc(kmeansClock);
    assert(numel(pred) == s && all(isfinite(pred(:))) && numel(unique(pred)) == c, ...
        'Invalid clustering output.');
    times = [buildTime,eigTime,kmeansTime,toc(totalClock)];
end

function [S_tilde,G] = build_small_kernels(E)
    [s,m] = size(E);
    assert(all(isfinite(E(:))), 'Base partition labels must be finite.');

    label = cell(m,1); ell = cell(m,1); k = zeros(m,1);
    S_tilde = cell(m,1); B = cell(m,1); G = cell(m,1);

    % Partition bases and self-context
    for u = 1:m
        [~,~,label{u}] = unique(E(:,u),'sorted');
        k(u) = max(label{u});
        assert(k(u)>=2,'Each base partition must contain at least two clusters.');
        ell{u} = accumarray(label{u},1,[k(u),1],@sum,0);
        S_tilde{u} = sparse((1:s)',label{u},1./sqrt(ell{u}(label{u})),s,k(u));
        B{u} = diag(ell{u});
    end

    % Context accumulation
    for u = 1:m-1
        for v = u+1:m
            R_uv = sqrt(accumarray([label{u},label{v}],1,[k(u),k(v)],@sum,0));
            B{u} = B{u} + R_uv*R_uv.';
            B{v} = B{v} + R_uv.'*R_uv;
        end
    end

    % Source calibration
    for u = 1:m
        expectedDiag = m*ell{u};
        assert(all(abs(diag(B{u})-expectedDiag) <= 1e-10*expectedDiag), ...
            'Context accumulation invariant failed at source %d.',u);

        p_u = sqrt(ell{u}/s);
        J_u = eye(k(u))-p_u*p_u.';
        A_u = J_u*B{u}*J_u;
        A_u = (A_u+A_u.')/2;
        sigma_u = norm(A_u,'fro');

        assert(isfinite(sigma_u) && sigma_u > 0, ...
            'Invalid centered small kernel at source %d.',u);
        G{u} = A_u/sigma_u;
    end
end

function Y_shift = shifted_kernel_matvec(X,S_tilde,G)
    mu = mean(X,1);
    X_c = bsxfun(@minus,X,mu);
    Y_shift = zeros(size(X));
    m = numel(S_tilde);
    for u = 1:m
        Y_shift = Y_shift + S_tilde{u}*(G{u}*(S_tilde{u}.'*X_c));
    end
    Y_shift = Y_shift/m;
    Y_shift = bsxfun(@minus,Y_shift,mean(Y_shift,1));
    Y_shift = bsxfun(@minus,Y_shift,mu);
end
