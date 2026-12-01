function v = ttEval(G, axes, x)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%TTEVAL  Evaluate a tensor-train surrogate at arbitrary points, by contracting
%   each core against the linear interpolation weights of that axis.
%
%   v = ttEval(G, axes, x) with cores G{k}, grid nodes axes{k} (ascending) and
%   query points x (m x d) returns the m surrogate values. For a point that
%   falls on a grid node the result is the tensor entry itself, so this is an
%   interpolation of the compressed tensor and never a refit: no parameter of
%   the surrogate is adjusted by the query.
%
%   Points outside an axis range are clamped to its end nodes. In the campaign
%   the sampling ranges are the axis ranges, so clamping acts at round-off
%   level only.

d = numel(G);
m = size(x,1);
v = zeros(m,1);
for q = 1:m
  M = 1;                                        % 1 x r0
  for k = 1:d
    nodes = axes{k}(:);
    w = interpWeights(nodes, x(q,k));           % n_k x 1, sums to one
    Gk = G{k};                                  % r_{k-1} x n_k x r_k
    rkm = size(Gk,1); nk = size(Gk,2); rk = size(Gk,3);
    T = reshape(permute(Gk,[2 1 3]), nk, rkm*rk);
    Gw = reshape(w.'*T, rkm, rk);
    M = M*Gw;
  end
  v(q) = M;
end
end

function w = interpWeights(nodes, xq)
% Linear interpolation between the two neighbouring nodes, in the LOG of the
% coordinate when the axis is log spaced. The field response is close to a power
% law in the fracture spacing, so interpolating that axis linearly in the
% coordinate leaves a systematic positive bias: a straight chord across a convex
% function lies above it, and the error is then bias rather than scatter.
n = numel(nodes);
w = zeros(n,1);
if xq <= nodes(1), w(1) = 1; return; end
if xq >= nodes(n), w(n) = 1; return; end
j = find(nodes <= xq, 1, 'last');
useLog = all(nodes > 0) && n > 2 && ...
         max(abs(diff(log(nodes(:))) - mean(diff(log(nodes(:)))))) < 1e-8;
if useLog
  h = log(nodes(j+1)) - log(nodes(j));
  t = (log(xq) - log(nodes(j)))/h;
else
  h = nodes(j+1)-nodes(j);
  t = (xq-nodes(j))/h;
end
w(j) = 1-t; w(j+1) = t;
end
