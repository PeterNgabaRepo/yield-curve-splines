function minimum = mc_min_discount(a,knots)
% Written by Dongwei Zhang.
% Minimum over every closed cubic segment, subject to floating-point tolerance.
a=a(:); assert(numel(a)==numel(knots)+1,'Coefficient count mismatch.');
minimum=Inf;
for j=1:numel(knots)-1
    L=knots(j); h=knots(j+1)-L;
    [B,B1,B2]=mc_basis([L;L+h],knots);
    c0=1+B(1,:)*a; c1=B1(1,:)*a; c2=B2(1,:)*a/2;
    c3=(B2(2,:)-B2(1,:))*a/(6*h);
    % Use local coordinate x=(t-L)/h, so root selection uses [0,1].
    polyder=[3*c3*h^3,2*c2*h^2,c1*h];
    first=find(polyder~=0,1); rt=[];
    if ~isempty(first), rt=roots(polyder(first:end)); end
    rt=real(rt(abs(imag(rt))<1e-9)); rt=rt(rt>0 & rt<1);
    u=h*[0;1;rt(:)]; values=c0+c1*u+c2*u.^2+c3*u.^3;
    minimum=min(minimum,min(values));
end
end
