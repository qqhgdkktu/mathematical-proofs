\\ Reproduce the counts in rStation discussion 252, comment J3f9zmYGHXecT63E.
\\ Run with gp -fq < check_ranks.gp
default(nbthreads,1);
\\ E(a,b) has equation y^2 = x(x+a)(x+b).
rankcert(a,b)={
  my(E=ellinit([0,a+b,0,a*b,0]),r=ellrank(E));
  if(r[1]!=r[2],r=ellrank(E,3));
  if(r[1]!=r[2],error("unresolved rank bounds ",[a,b,r[1],r[2]]));
  return(r[1]);
}
check(B)={
  my(total=0,base=0,nonsq=0,aux=0,auxns=0,both=0,w,u,v,s,t,q,rows=List());
  for(a=1,B,for(b=a+1,B,
    if(a^2+b^2>B^2,break);
    if(gcd(a,b)!=1 || !issquare(a^2+b^2,&w),next);
    total++;
    if(rankcert(a^4,b^4)!=0,next);
    base++;
    s=rankcert(2*a*b,w^2);
    t=rankcert(-2*a*b,w^2);
    q=rankcert(a^2,b^2);
    if(!issquare(w),nonsq++);
    if(s*t*q==0,aux++;if(!issquare(w),auxns++));
    if(s==0 && t==0,both++);
    listput(rows,[w,a,b,s,t,q]);
  ));
  print("B, triples, base rank 0, nonsquare base, any auxiliary rank 0, same with nonsquare, both signs rank 0");
  print([B,total,base,nonsq,aux,auxns,both]);
  print("Rows with base rank 0 as [w,a,b,rank(+),rank(-),rank(CD)]");
  for(i=1,#rows,print(vecsort(Vec(rows))[i]));
}
check(300);
check(500);
