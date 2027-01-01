\\ Auxiliary point search after rStation 320 v1, for the model F at 730757.
\\ Run with PARI/GP 2.17 using gp -fq -s 128M last-row-search.gp
\\ This finite check is independent of the rank and Selmer proofs.
quartic(n,h,a,d,e) = a*(d*x^2-e)^2 - (n-h)^2*x^2;
searchbox(B) = {
  my(n=20650103287241, h=2799790787241, S=20459421725000);
  my(keys=[1361,61081,1361*61081], counts=vector(3), hits=0);
  my(f=quartic(29,21,29,3,7), ctrl=hyperellratpoints(f,6));
  if(n^2-h^2!=S^2 || n<=h || gcd(n,S)!=1, error("model"));
  if(subst(f,x,5)!=364^2 || !sum(j=1,#ctrl,abs(ctrl[j][1])==5 && abs(ctrl[j][2])==364),error("positive control"));
  print("control (r,s,t) = (5,1,364) OK");
  for(i=1,3,
    my(a=keys[i], N=n*h/a);
    if(type(N)!="t_INT" || !issquarefree(a),error("input"));
    fordiv(N,d,
      my(e=N/d);
      if(d>e,next);
      counts[i]++;
      my(P=hyperellratpoints(quartic(n,h,a,d,e),B+1,1));
      if(#P,
        my(r=abs(numerator(P[1][1])),s=denominator(P[1][1]),t=abs(P[1][2])*s^2);
        if(t^2+((n-h)*r*s)^2!=a*(d*r^2-e*s^2)^2 || t^2+((n+h)*r*s)^2!=a*(d*r^2+e*s^2)^2,error("recovery"));
        hits++;
        print("inspect ",[a,d,e,r,s,t])
      )
    );
    print("class ",a,", forms ",counts[i])
  );
  if(counts!=[448,224,112],error("count"));
  print("box ",B,", forms ",vecsum(counts),", forms with a hit ",hits)
}
searchbox(50000)
