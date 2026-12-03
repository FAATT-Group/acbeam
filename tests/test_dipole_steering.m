function test_dipole_steering()
% TEST_DIPOLE_STEERING  Validation suite for acbeam.steering.dipole.
%
% The reference field is computed independently from Liu, Quayle, Dowling
% & Sijtsma (2008), Eqs. (13)-(17), for a compact dipole in uniform flow.
% acbeam uses Mach > 0 for a flow towards -x of the array coordinates, so
% the reference uses the flow vector M = [-Mach, 0, 0].
%
% Tests covered:
%   1. Field shape: p ./ g is constant over the microphones (X, Y, Z axes)
%   2. Level: b = |s|^2 at the source point, DR off and DR on, any axis
%   3. Mach = 0 limit: directivity |D| = |cos(theta)|
%   4. Peak of the DBF map within two grid steps (10 mm) of the source.
%      The level-exact normalization moves the peak slightly when |g|
%      varies fast across the grid (X dipole near its nodal plane), the
%      same level vs location trade-off of monopole steering vectors
%      (Sarradj 2012).
%   5. GPU vs CPU (if a GPU is available)

    fprintf('=================================================================\n');
    fprintf('=== RUNNING test_dipole_steering VALIDATION SUITE             ===\n');
    fprintf('=================================================================\n\n');

    % Spiral array, 36 microphones, 0.3 m radius, plane z = 0
    k   = (0:35)';
    rad = 0.3 * sqrt((k + 0.5) / 36);
    ang = k * pi * (3 - sqrt(5));
    mics = [rad .* cos(ang), rad .* sin(ang), zeros(36, 1)];

    c  = 343;
    xi = [0.03 -0.02 0.6];
    f  = 4000;
    axesN = eye(3);
    names = 'XYZ';

    cfg = acbeam.config.default();
    cfg.physics.c = c;
    cfg.physics.Mach = 0.117;
    cfg.mesh.z = xi(3);
    cfg.compute.use_gpu = false;
    pt.X = xi(1); pt.Y = xi(2); pt.gridSize = [1 1];

    %% 1. Field shape
    fprintf('Test 1: field shape (Mach = %.3f, f = %d Hz)\n', cfg.physics.Mach, f);
    for a = 1:3
        p = liuField(mics, xi, axesN(a, :), [-cfg.physics.Mach 0 0], c, f);
        g = acbeam.steering.dipole(mics, pt, cfg, frequency=f, dipole_axis=axesN(a, :), ...
            normalized=false, verbose=false);
        q = p ./ g;
        spread = max(abs(q - mean(q))) / abs(mean(q));
        assert(spread < 1e-10, 'test_dipole_steering:shape', ...
            '%c-dipole: p./g varies over the array (%.2e).', names(a), spread);
        fprintf('  %c-dipole: max|q - mean(q)|/|mean(q)| = %.1e  PASS\n', names(a), spread);
    end

    %% 2. Level recovery, DR off and on
    fprintf('Test 2: level recovery b = |s|^2\n');
    s = 0.37 - 0.21i;
    for dr = [false true]
        cfg.proc.DiagonalRemove = dr;
        for a = 1:3
            g = acbeam.steering.dipole(mics, pt, cfg, frequency=f, dipole_axis=axesN(a, :), ...
                normalized=false, verbose=false);
            h = acbeam.steering.dipole(mics, pt, cfg, frequency=f, dipole_axis=axesN(a, :), ...
                verbose=false);
            p = s * g;
            C = p * p';
            if dr, C = C - diag(diag(C)); end
            b = real(h' * C * h);
            err = abs(b / abs(s)^2 - 1);
            assert(err < 1e-10, 'test_dipole_steering:level', ...
                '%c-dipole, DR = %d: b/|s|^2 - 1 = %.2e.', names(a), dr, err);
            fprintf('  DR = %d, %c-dipole: |b/|s|^2 - 1| = %.1e  PASS\n', dr, names(a), err);
        end
    end
    cfg.proc.DiagonalRemove = false;

    %% 3. Mach = 0 limit
    fprintf('Test 3: Mach = 0 directivity\n');
    cfg0 = cfg; cfg0.physics.Mach = 0;
    for a = 1:3
        gd = acbeam.steering.dipole(mics, pt, cfg0, frequency=f, dipole_axis=axesN(a, :), ...
            normalized=false, verbose=false);
        gm = acbeam.steering.monopole(mics, pt, cfg0, frequency=f, normalized=false, verbose=false);
        r  = mics - xi;
        cosT = (r * axesN(a, :)') ./ vecnorm(r, 2, 2);
        err = max(abs(abs(gd ./ gm) - abs(cosT)));
        assert(err < 1e-12, 'test_dipole_steering:mach0', '%c-dipole: |D| ~= |cos|.', names(a));
        fprintf('  %c-dipole: max||D| - |cos(theta)|| = %.1e  PASS\n', names(a), err);
    end

    %% 4. Peak at the source location
    fprintf('Test 4: DBF map peak at the source\n');
    [X, Y] = meshgrid(xi(1) + (-0.2:0.005:0.2), xi(2) + (-0.2:0.005:0.2));
    mesh.X = X; mesh.Y = Y; mesh.gridSize = size(X);
    for a = 1:3
        p = liuField(mics, xi, axesN(a, :), [-cfg.physics.Mach 0 0], c, f);
        h = acbeam.steering.dipole(mics, mesh, cfg, frequency=f, dipole_axis=axesN(a, :), ...
            verbose=false);
        b = real(sum(conj(h) .* ((p * p') * h), 1));
        [~, i] = max(b);
        d = hypot(X(i) - xi(1), Y(i) - xi(2));
        assert(d < 0.0101, 'test_dipole_steering:peak', '%c-dipole: peak %.1f mm off.', names(a), 1e3 * d);
        fprintf('  %c-dipole: peak offset = %.1f mm  PASS\n', names(a), 1e3 * d);
    end

    %% 5. GPU vs CPU
    if gpuDeviceCount > 0
        fprintf('Test 5: GPU vs CPU\n');
        cfgG = cfg; cfgG.compute.use_gpu = true;
        hC = acbeam.steering.dipole(mics, mesh, cfg,  frequency=[f 2 * f], dipole_axis=[0 1 0], verbose=false);
        hG = gather(acbeam.steering.dipole(mics, mesh, cfgG, frequency=[f 2 * f], dipole_axis=[0 1 0], verbose=false));
        err = max(abs(hG(:) - hC(:))) / max(abs(hC(:)));
        assert(err < 1e-10, 'test_dipole_steering:gpu', 'GPU and CPU differ (%.2e).', err);
        fprintf('  max relative difference = %.1e  PASS\n', err);
    else
        fprintf('Test 5: skipped (no GPU)\n');
    end

    fprintf('\n=== test_dipole_steering: ALL TESTS PASSED ===\n\n');
end

function p = liuField(mics, xi, n, M, c, f)
% Far-field pressure of a unit compact dipole, Liu et al. (2008) Eq. (17).
r   = mics - xi;
Mr  = r * M(:);
b2  = 1 - sum(M.^2);
ra  = sqrt(Mr.^2 + b2 * sum(r.^2, 2));
dte = (-Mr + ra) / (c * b2);
gte = (-M + (Mr .* M + b2 * r) ./ ra) / (c * b2);
w   = 2 * pi * f;
p   = exp(-1i * w * dte) ./ (4 * pi * ra) .* (1i * w * (gte * n(:)));
end
