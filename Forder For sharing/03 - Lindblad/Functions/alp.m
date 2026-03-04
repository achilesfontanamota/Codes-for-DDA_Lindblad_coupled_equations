function y = alp(l, m, x)


if(nargin==2) 
    x=m;
    clear m;
    m=0;
end



if(abs(m)>abs(l)), y=zeros(size(x)); return; end


if(l<0), l=-l-1; end


cfnm=1;
if(m<0)
    m=-m;
    cfnm=(-1)^m*factorial(l-m)/factorial(l+m);
end


cl=(-1)^m*cfnm*factorial(2*l)/((2^l)*factorial(l)*factorial(l-m));
maxcf=abs(cl);
px=l-m;

x2=x.*x;


y=cl*ones(size(x));

for j=l-1:-1:0

    if(px<2), break; end

    cl=-(j+j+2-l-m)*(j+j+1-l-m)/(2*(j+j+1)*(l-j))*cl;
    
    if(maxcf<abs(cl)), maxcf=abs(cl); end

    y=y.*x2 + cl;

    px=px-2;
end



if(px==1), y=y.*x; end


if(m==0), return; end

x2=1-x2;

for j=1:floor(m/2), y=y.*x2; end

if(m~=2*floor(m/2)), y=y.*sqrt(x2); end




