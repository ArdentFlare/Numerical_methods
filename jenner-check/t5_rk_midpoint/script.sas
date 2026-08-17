proc iml;
/* ###############: RUNGE KUTTA MIDPOINT */

/* create module for equation */
start f(y,t);
return y-t##2+1;
finish;

/* module for order 2 */
start f2(y,t);
return (y-t##2+1)-2#t;
finish;


/* create Euler's method module  */
start RKMid(t0,t1,n,y0);

/* stepsize equation */
h = (t1 - t0)/n;
print h;
wo = y0;

/* create table to show Euler's algorithm solutions */
T = j(n+1,8);

do i=1 to n+1;
T[i,1]=i-1;
end;
/* fill in  rows using Euler's Method */
do j = 1 to n+1;
T[j,2]=t0;
T[j,3]=t0+(h/2);
T[j,4]=wo;
T[j,5]=f(wo,t0);
T[j,6]=wo+(h/2)#f(wo,t0);
T[j,7]=f(wo+(h/2)#f(wo,t0),t0+h/2);
T[j,8]=wo+(h/2)#f(wo+(h/2),t0+(h/2)#f(wo,t0));
t0=t0+h;
wo=T[j,8];

end;

l = {"i" "ti" "ti+h/2" "wi" "f(ti,wi)" "wo+(h/2)f(ti,wi)" "f(ti+h/2,wi+(h/2)f(ti,wi)" "wi+1"};
name = {"Runge Kutta Midpoint"};
print T[colname =l label = name];

finish;
run RKMid(0,2,10,0.5);
