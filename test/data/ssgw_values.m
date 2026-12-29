% Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
% Run with the published SSGW function on the Octave path. Rows begin with SSGW_ROW.
% The returned velocities are in the travelling frame, w_complex = u-iw.
set(0, 'defaultfigurevisible', 'off');
pause('off');
cases = [Inf, 0.1, 256; 1, 0.1, 256; 0.4, 0.025, 512; Inf, 0.4, 2048; Inf, 0.43, 4096];
if strcmp(getenv('HOS_SSGW_LIMIT'), '1')
    cases = [Inf, 0.44, 32768];
end
for ii = 1:rows(cases)
    depth = cases(ii,1);
    steepness = cases(ii,2);
    n = cases(ii,3);
    [z,w,p] = SSGW(depth, steepness, n, 1e-14);
    k = p(2);
    for j = [1, 1+floor(length(z)/13), 1+floor(length(z)/4)]
        x = k*real(z(j));
        elevation = k*imag(z(j));
        u = sqrt(k)*(p(4)+real(w(j)));
        vertical = -sqrt(k)*imag(w(j));
        values = [depth, steepness, n, sqrt(k)*p(4), k*p(7), k*p(8), ...
                  k^1.5*p(9), k^2*p(10), k^2*p(11), x, elevation, u, vertical];
        fprintf('SSGW_ROW %.17g', values(1));
        fprintf(',%.17g', values(2:end));
        fprintf('\n');
    end
    close all;
end
