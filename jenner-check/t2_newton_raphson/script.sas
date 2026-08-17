proc iml;
/* ################: NEWTONS METHOD FOR SYSTEMS */

start f(x,y);
y1 =x#y - sin(x##2+y##2)-log(22/7);
return y1;
finish;
pie = constant("pi");

start g(x,y);
y2 = exp(x#y)+x##2+y##2-9;
return y2;
finish;

start fx(x,y);
y3 = y - cos(x##2+y##2)#2#x;
return y3;
finish;

start fy(x,y);
y4 =  x - cos(x##2+y##2)#2#y;
return y4;
finish;

start gx(x,y);
y5 = exp(x#y)#(y)+2#x ;
return y5;
finish;

start gy(x,y);
y6 =  exp(x#y)#(x)+2#y;
return  y6;
finish;

a = 2.5;
b = 0.5;
n = 12;

start NRaph(a,b,n,e);

t = j(n,2);
t[1,1] = a;
t[1,2] = b;

do i = 2 to n;

sol1 = t[i-1,1]//t[i-1,2];
print sol1;
f = f(t[i-1,1],t[i-1,2])//g(t[i-1,1],t[i-1,2]);
print f;
J = (fx(t[i-1,1],t[i-1,2])||fy(t[i-1,1],t[i-1,2]))//(gx(t[i-1,1],t[i-1,2])||gy(t[i-1,1],t[i-1,2]));
print j;
Jinverse = inv(j);
print Jinverse;
sol2 = sol1 -inv(J)*f;
print sol2;
a2 = sol2[1,1];
b2 = sol2[2,1];

t[i,1] = a2;
t[i,2] = b2;

end;
return t;
finish;

tay = NRaph(a,b,n,0.00001);
print tay;
