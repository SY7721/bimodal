function x = observed_dist(dist, p, M)
% Distribution of detected mRNA counts, P(m), m = 0..M, when each of n latent
% transcripts (distribution dist, n = 0,1,...) is captured with probability p.
N = length(dist);
x = zeros(1, M+1);
for t = 1:M+1
    i_range = t:N;
    x(t) = sum(binopdf(t-1, i_range-1, p) .* dist(i_range));
end
end
