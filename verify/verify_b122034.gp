print("PARI verifier started");

cuberootfloor(n)={
  my(r=sqrtnint(n,3));
  while((r+1)^3 <= n, r++);
  while(r^3 > n, r--);
  r;
}

witnesses(p)={
  my(v=List(), t, a);
  for(b=1, cuberootfloor(p-1),
    t = p - b^3;
    if(issquare(t),
      a = sqrtint(t);
      listput(v, [a,b]);
    );
  );
  Vec(v);
}

verify_one(n,p)={
  if(!isprime(p), error("not prime at n=", n, " p=", p));
  my(w=witnesses(p));
  if(#w != 5,
    print("bad n=", n, " p=", p);
    print("witnesses=", w);
    error("wrong representation count");
  );
  if(n % 100 == 0, print("verified ", n, " terms; p=", p));
}

read("verify_calls.gp");
print("OK: verification completed.");
