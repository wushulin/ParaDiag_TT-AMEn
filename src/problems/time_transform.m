function Y = time_transform(X, problem, direction)
%TIME_TRANSFORM Computes tau^2*V^{-1} or V without explicitly forming Fourier matrices.
% Inputs and outputs are Ns-by-Nt arrays with time layers in columns.

arguments
    X double
    problem struct
    direction (1,:) char {mustBeMember(direction, {'to_blocks','from_blocks'})}
end

Nt = problem.Nt;
if size(X, 2) ~= Nt
    error('TTAMEN:TimeShape', 'Expected %d time columns.', Nt);
end
gamma = reshape(problem.time.gamma, 1, []);
switch direction
    case 'to_blocks'
        Y = problem.tau^2 * sqrt(Nt) * ifft(X .* gamma, [], 2);
    case 'from_blocks'
        Y = (fft(X, [], 2) / sqrt(Nt)) .* (1 ./ gamma);
end
end
