function [D,z,fwd]=mc_eval(fit,t)
% Written by Dongwei Zhang.
% D: PV of one currency unit. z/fwd: annual decimal, continuous compounding.
t=t(:);[B,B1]=mc_basis(t,fit.Knots);D=1+B*fit.a;
assert(all(D>0),'Logarithm requires positive discount factors.');
z=zeros(size(t));pos=t>0;z(pos)=-log(D(pos))./t(pos);
z(~pos)=-B1(~pos,:)*fit.a; % D(0)=1, so limit is minus the FIRST derivative D'(0).
fwd=-(B1*fit.a)./D;
end
