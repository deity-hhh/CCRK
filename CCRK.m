function [pred,times] = CCRK(E,c,seed,replicates,kmeansMaxit,maxReducedBytes)
    totalClock = tic;
    s = size(E,1);

    buildClock = tic;
    [S_tilde,G,Gamma,k] = build_small_kernels(E,c,maxReducedBytes);
    buildTime = toc(buildClock);

    % Spectral embedding
    eigClock = tic;
    [H,ev] = reduced_spectral(S_tilde,G,Gamma,k,c);
    clear Gamma;
    assert(isreal(H) && isreal(ev) && ...
        all(isfinite(H(:))) && all(isfinite(ev(:))), ...
        'Invalid spectral embedding.');
    eigTime = toc(eigClock);
    clear S_tilde G;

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
    pred = pred(:);
    assert(numel(pred) == s && all(isfinite(pred(:))) && numel(unique(pred)) == c, ...
        'Invalid clustering output.');
    times = [buildTime,eigTime,kmeansTime,toc(totalClock)];
end

function [S_tilde,G,Gamma,k] = build_small_kernels(E,c,maxReducedBytes)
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
    end

    % Reuse the existing contingency tables for S_tilde' * S_tilde.
    R = sum(k);
    r = R-m;
    offsets = [0;cumsum(k)];
    % Before allocating dense Gram or B, reject oversized reduced problems.
    assert(r>=c,'CCRK:ReducedRank','Reduced dimension is smaller than the target cluster count.');
    assert(8*(double(R)^2+4*double(r)^2)<=maxReducedBytes, ...
        'CCRK:WorkspaceLimit','Estimated reduced workspace exceeds the configured limit.');
    Gamma = eye(R);
    rows = (1:s)';
    for u = 1:m
        S_tilde{u} = sparse(rows,label{u},1./sqrt(ell{u}(label{u})),s,k(u));
        B{u} = diag(ell{u});
    end
    clear rows;

    % Context accumulation and normalized contingency blocks.
    for u = 1:m-1
        iu = offsets(u)+1:offsets(u+1);
        for v = u+1:m
            W_uv = accumarray([label{u},label{v}],1,[k(u),k(v)],@sum,0);
            R_uv = sqrt(W_uv);
            B{u} = B{u} + R_uv*R_uv.';
            B{v} = B{v} + R_uv.'*R_uv;
            iv = offsets(v)+1:offsets(v+1);
            Gamma_uv = W_uv./sqrt(ell{u}*ell{v}.');
            Gamma(iu,iv) = Gamma_uv;
            Gamma(iv,iu) = Gamma_uv.';
        end
    end

    clear label W_uv R_uv Gamma_uv;

    % Source calibration
    for u = 1:m
        expectedDiag = m*ell{u};
        assert(all(abs(diag(B{u})-expectedDiag) <= 1e-10*expectedDiag), ...
            'Context accumulation invariant failed at source %d.',u);

        p_u = sqrt(ell{u}/s);
        % J*B*J via rank-one updates, O(k_u^2).
        a_u = B{u}*p_u;
        A_u = B{u}-p_u*a_u.'-a_u*p_u.'+(p_u.'*a_u)*(p_u*p_u.');
        A_u = (A_u+A_u.')/2;
        sigma_u = norm(A_u,'fro');

        assert(isfinite(sigma_u) && sigma_u > 0, ...
            'Invalid centered small kernel at source %d.',u);
        G{u} = A_u/sigma_u;
    end
end

function [H,ev] = reduced_spectral(S_tilde,G,Gamma,k,c)
    % G_u/m = F_u*F_u'; Q = [S_tilde_u*F_u]_u.
    % Build Q'*Q from contingency blocks, without forming Q or K*.
    m = numel(k);
    R = sum(k);
    r = R-m;
    offsets = [0;cumsum(k)];
    reducedOffsets = [0;cumsum(k-1)];
    F = cell(m,1);
    for u = 1:m
        [U,D] = eig(G{u});
        [w,idx] = sort(diag(D),'descend');
        % Theoretical rank is k_u-1. Do not silently truncate a numerically
        % ambiguous positive spectrum or divide by near-zero eigenvalues.
        assert(isreal(w) && all(isfinite(w)) && ...
            w(k(u)-1)>max(1e-14,1e-12*max(abs(w))) && ...
            abs(w(end))<=1e-10*max(1,max(abs(w))), ...
            'CCRK:ReducedRank','Unexpected numerical rank at source %d.',u);
        F{u} = bsxfun(@times,U(:,idx(1:k(u)-1)),sqrt(w(1:k(u)-1).'/m));
    end

    % Construct the reduced Gram matrix
    M = zeros(r,r);
    for u = 1:m
        iu = offsets(u)+1:offsets(u+1);
        au = reducedOffsets(u)+1:reducedOffsets(u+1);
        M(au,au) = F{u}.'*F{u};
        for v = u+1:m
            iv = offsets(v)+1:offsets(v+1);
            av = reducedOffsets(v)+1:reducedOffsets(v+1);
            M_uv = F{u}.'*Gamma(iu,iv)*F{v};
            M(au,av) = M_uv;
            M(av,au) = M_uv.';
        end
    end

    % Dense symmetric eigenproblem of size (R-m)-by-(R-m).
    [V,D] = eig(M);
    [w,idx] = sort(diag(D),'descend');
    ev = w(1:c);
    V = V(:,idx(1:c));
    clear M D;
    assert(isreal(ev) && all(isfinite(ev)) && ...
        ev(end)>max(1e-12,1e-10*max(abs(ev))), ...
        'CCRK:ReducedRank','Insufficient positive eigenvalues of the consensus kernel.');

    % H = Q*V_c*Lambda_c^(-1/2), via one sparse lifting operation per source.
    H = zeros(size(S_tilde{1},1),c);
    for u = 1:m
        au = reducedOffsets(u)+1:reducedOffsets(u+1);
        H = H+S_tilde{u}*(F{u}*V(au,:));
    end
    H = bsxfun(@rdivide,H,sqrt(ev.'));
end

