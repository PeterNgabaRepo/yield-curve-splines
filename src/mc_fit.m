function fit=mc_fit(times,cash,price,knots,scales,minD)
% Written by Dongwei Zhang.
% Same spline space as McCulloch; discrete pretax cash-flow price fitting.
% This is NOT spline(maturities,YTM). Basis values enter every pricing row.
if nargin<5,scales=ones(numel(price),1);end
if nargin<6,minD=1e-10;end
price=price(:);scales=scales(:);n=numel(price);k=numel(knots)+1;
assert(n>k,'Need n > k: more securities than fitted coefficients.');
assert(iscell(times)&&iscell(cash)&&numel(times)==n&&numel(cash)==n,'Cash-flow dimensions mismatch.');
assert(numel(scales)==n&&all(isfinite(scales))&&all(scales>0),'Positive error scales required.');
assert(all(isfinite(price))&&all(price>0),'Positive finite observed dirty prices required.');
X=zeros(n,k);base=zeros(n,1);
for i=1:n
    t=times{i}(:);c=cash{i}(:);
    assert(numel(t)==numel(c)&&~isempty(t)&&all(isfinite([t;c])) ...
        &&all(t>0)&&all(diff(t)>0)&&all(c>=0)&&any(c>0),'Invalid payment vector.');
    B=mc_basis(t,knots); X(i,:)=c'*B; base(i)=sum(c);
end
y=price-base;
A=bsxfun(@rdivide,X,scales);b=y./scales;
scale=sqrt(sum(A.^2,1));assert(all(scale>0),'Zero design column.');
As=bsxfun(@rdivide,A,scale);sing=svd(As,0);
assert(sing(end)>max(size(As))*eps(sing(1)),'Rank-deficient price design; change documented K/knots.');
beta=As\b; a=beta./scale'; % Column scaling changes coordinates, not the curve.
phat=base+X*a;e=price-phat;minimum=mc_min_discount(a,knots);
assert(minimum>minD,'Nonpositive/too-small discount factor inside a cubic segment; do not clip it.');
fit=struct('a',a,'Knots',knots,'K',k,'N',n,'Observed',price, ...
    'Fitted',phat,'Residual',e,'RMSE',sqrt(mean(e.^2)),'MAE',mean(abs(e)), ...
    'MaxAE',max(abs(e)),'MinDiscount',minimum,'Condition',sing(1)/sing(end), ...
    'Design',X,'Base',base,'Scales',scales);
end
