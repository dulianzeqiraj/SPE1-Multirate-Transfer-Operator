function [G, ranks, err] = ttsvd_nd(A, tol)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%TTSVD_ND  Tensor-train decomposition of a d-dimensional array by successive
%   singular value decompositions, with a prescribed relative accuracy.
%
%   [G, ranks, err] = ttsvd_nd(A, tol) returns cores G{k} of size
%   r(k-1) x n(k) x r(k), with r(0) = r(d) = 1, such that the reconstruction
%   satisfies ||A - A_tt||_F <= tol * ||A||_F. The rank at each separation is
%   the smallest one whose discarded singular values carry less than
%   tol*||A||_F/sqrt(d-1) in the Frobenius norm, which is the standard
%   quasi-optimality criterion of the TT-SVD (Oseledets 2011). ERR is the
%   realized relative error, measured against the full array.
%
%   This generalizes the three-dimensional ttsvd3 used by run_tensortrain_uq
%   to any number of axes, which is needed once the uncertain inputs are the
%   fracture statistics and the effective stress rather than two axes.

n = size(A);
d = numel(n);
nrm = norm(A(:));
if nrm == 0
  G = cell(1,d); r = ones(1,d+1);
  for k = 1:d, G{k} = zeros(1,n(k),1); end
  ranks = r(2:end-1); err = 0; return;
end
delta = tol*nrm/sqrt(max(d-1,1));

G = cell(1,d);
r = ones(1,d+1);
C = reshape(A, n(1), []);
for k = 1:d-1
  C = reshape(C, r(k)*n(k), []);
  [U,S,V] = svd(C, 'econ');
  s = diag(S);
  % smallest rank whose discarded tail is below delta
  tail = sqrt(flip(cumsum(flip(s.^2))));           % tail(j) = norm of s(j:end)
  idx = find(tail <= delta, 1);
  if isempty(idx), rk = numel(s); else, rk = max(idx-1, 1); end
  r(k+1) = rk;
  G{k} = reshape(U(:,1:rk), r(k), n(k), rk);
  C = S(1:rk,1:rk)*V(:,1:rk)';
end
G{d} = reshape(C, r(d), n(d), 1);
ranks = r(2:end-1);

% realized error
Afull = ttFull(G, n);
err = norm(Afull(:)-A(:))/nrm;
end

function A = ttFull(G, n)
d = numel(G);
A = reshape(G{1}, size(G{1},2), size(G{1},3));
for k = 2:d
  Gk = G{k};
  rkm = size(Gk,1); nk = size(Gk,2); rk = size(Gk,3);
  A = A*reshape(Gk, rkm, nk*rk);
  A = reshape(A, [], rk);
end
A = reshape(A, n);
end
