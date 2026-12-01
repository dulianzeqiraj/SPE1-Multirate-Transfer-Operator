function [al, b] = shellSpectrum(aS, J)
% Author: Dulian Zeqiraj, Department of Energy Resources, Faculty of
% Geology and Mining, Polytechnic University of Tirana.
% Contact: dulian.zeqiraj@fgjm.edu.al
%
%SHELLSPECTRUM  Rates and weights of the nested-shell model as a multirate kernel.
%
%   The chain of J shells of equal volume, the first exchanging with the
%   fracture at 2 aS and each with the next at aS, is a linear system, so its
%   response to a fracture history is that of J parallel modes whose rates are
%   minus the eigenvalues of the chain and whose weights follow from the
%   eigenvectors. [al, b] = shellSpectrum(aS, J) returns them, with sum(b) = 1,
%   for use with kernelResponse.

bw = ones(J,1)/J;
g = [2*aS; aS*ones(J-1,1)];
A = zeros(J,J);
for k = 1:J
  A(k,k) = -g(k)/bw(k);
  if k > 1, A(k,k-1) = g(k)/bw(k); end
  if k < J
    A(k,k) = A(k,k) - g(k+1)/bw(k);
    A(k,k+1) = g(k+1)/bw(k);
  end
end
[V, D] = eig(A); lam = real(diag(D));
c0 = V\(-ones(J,1));                             % step response: m(t) = 1 + V exp(lam t) c0
w = -real((bw.'*V).'.*c0);                       % sum_j w_j (1 - exp(lam_j t))
al = -lam; b = w/sum(w);
end
