function G = nonuniform_fd(x)
%NONUNIFORM_FD  Three-point finite-difference weights on the measured nodes.
%
%   Analytical spots are often unevenly spaced (profiles merged from several
%   sessions or instruments, a finer step near the rim, ...). The solvers
%   therefore work on the true node positions instead of an average spacing.
%   For interior node i with hm = x(i)-x(i-1) and hp = x(i+1)-x(i):
%
%     d2u/dx2 ~ am*u(i-1) + a0*u(i) + ap*u(i+1)
%               am = 2/(hm(hm+hp)),  ap = 2/(hp(hm+hp)),  a0 = -(am+ap)
%     du/dx   ~ bm*u(i-1) + b0*u(i) + bp*u(i+1)       (centered, 2nd order)
%               bm = -hp/(hm(hm+hp)), bp = hm/(hp(hm+hp)), b0 = (hp-hm)/(hm*hp)
%
%   On a uniform grid these reduce to the usual (1,-2,1)/dx^2 and
%   (-1,0,1)/(2dx) stencils, so evenly spaced profiles give the same results
%   as before.
%
%   In : x (um), node positions, rim first, strictly increasing.
%   Out: struct with fields
%        hm, hp      [nodes-2 x 1] spacing to the previous / next node
%        am, a0, ap  second-derivative weights (interior nodes)
%        bm, b0, bp  centered first-derivative weights (interior nodes)
%        h_first     x(2)-x(1);   h_last  x(n)-x(n-1)
%        hloc        [nodes x 1] smallest spacing adjacent to each node (for the
%                    explicit stability limits and the cell Peclet number)

x = x(:);
h = diff(x);
if any(~isfinite(h)) || any(h <= 0)
    error('nonuniform_fd:badSpacing', ...
        ['Node positions must be strictly increasing with no repeated values ' ...
         '(check for duplicate distances in the profile).']);
end

hm = h(1:end-1);
hp = h(2:end);
G.hm = hm;
G.hp = hp;

G.am = 2./(hm.*(hm + hp));
G.ap = 2./(hp.*(hm + hp));
G.a0 = -(G.am + G.ap);

G.bm = -hp./(hm.*(hm + hp));
G.bp =  hm./(hp.*(hm + hp));
G.b0 = (hp - hm)./(hm.*hp);

G.h_first = h(1);
G.h_last  = h(end);
G.hloc    = [h(1); min(hm, hp); h(end)];
end
