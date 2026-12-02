/********************************************************************************
   EQUATIONS GIVEN BY GRUENEWALD
********************************************************************************/

function IgusaClebschFromSatake(ss)
  // Get the Igusa--Clebsch invariants from the s2,s3,s5,s6
  s2,s3,s5,s6 := Explode(ss);
  D := 12*s5 - 5*s2*s3;
  I10 := D / 14580;
  I2 := 5*(48*s6 - 3*s2^3 - 8*s3^2) / (3*D);
  I4 := s2/3;
  I6 := (I2*s2 - 2*s3) /9;
  return [ I2, I4, I6, I10 ];
end function;


function SatakeFromIgusaClebsch(II)
  // Get the Satake coordinates from the Igusa--Clebsch coordinates
  I2,I4,I6,I10 := Explode(II);
  s2 := 3*I4;
  s3 := 3*(I2*I4 - 3*I6)/2;
  s5 := 15*(648*I10 + I2*I4^2 - 3*I4*I6)/8;
  s6 := 3*(972*I10*I2 + 2*I2^2*I4^2 - 12*I2*I4*I6 + 9*I4^3 + 18*I6^2)/16;
  return [s2,s3,s5,s6];
end function;


function SatakeSextic(ss)
  // Output the Satake sextic polynomial cutting out QQ(A[2]).
  K := Universe(ss);
  P<X> := PolynomialRing(K);
  s2,s3,s5,s6 := Explode(ss);  
  return X^6 - (s2/2)*X^4 - (s3/3)*X^3 + (s2^2/16)*X^2 + (s2*s3/6 - s5/5)*X
         + (s2^3/96 + s3^2/18 - s6/6);
end function;


function GruenewaldHumbertEquation(D, vars)
  // Taken from Gruenewald
  e1,e2,e3 := Explode(vars);
  
  if D eq 5 then 
    // https://www.maths.usyd.edu.au/u/davidg/ThesisData/RosenhainHumbert/H5/h5.txt
    return e1^4*e2^2*e3^2 - 2*e1^4*e2*e3^2 + e1^4*e3^2 - 2*e1^3*e2^3*e3^2 + 2*e1^3*e2^3*e3
    - 2*e1^3*e2^2*e3^2 + 2*e1^3*e2*e3^3 + 4*e1^3*e2*e3^2 - 2*e1^3*e2*e3 -
    2*e1^3*e3^3 + e1^2*e2^4*e3^2 - 2*e1^2*e2^4*e3 + e1^2*e2^4 + 4*e1^2*e2^3*e3^2
    - 2*e1^2*e2^3*e3 - 2*e1^2*e2^3 - 4*e1^2*e2^2*e3^2 + 4*e1^2*e2^2*e3 +
    e1^2*e2^2 - 2*e1^2*e2*e3^3 + e1^2*e3^4 - 2*e1*e2^3*e3^3 + 2*e1*e2^3*e3 +
    4*e1*e2^2*e3^3 - 2*e1*e2^2*e3^2 - 2*e1*e2^2*e3 - 2*e1*e2*e3^4 + 2*e1*e2*e3^3
    + e2^2*e3^4 - 2*e2^2*e3^3 + e2^2*e3^2;
      
  elif D eq 8 then 
    // https://www.maths.usyd.edu.au/u/davidg/ThesisData/RosenhainHumbert/H8/h8.txt
    return 16*e1^4*e2^2*e3^2 - 16*e1^4*e2^2*e3 - 16*e1^4*e2*e3^2 + 16*e1^4*e2*e3 -
    16*e1^3*e2^3*e3^2 + 16*e1^3*e2^3*e3 - 16*e1^3*e2^2*e3^3 + 16*e1^3*e2^2*e3^2
    + 16*e1^3*e2*e3^3 - 16*e1^3*e2*e3 - e1^2*e2^4 + 16*e1^2*e2^3*e3^3 -
    16*e1^2*e2^3*e3 + 2*e1^2*e2^3 - 14*e1^2*e2^2*e3^2 + 14*e1^2*e2^2*e3 -
    e1^2*e2^2 - 16*e1^2*e2*e3^3 + 14*e1^2*e2*e3^2 + 2*e1^2*e2*e3 - e1^2*e3^4 +
    2*e1^2*e3^3 - e1^2*e3^2 + 2*e1*e2^4*e3 - 16*e1*e2^3*e3^3 + 14*e1*e2^3*e3^2 -
    2*e1*e2^3*e3 + 14*e1*e2^2*e3^3 - 12*e1*e2^2*e3^2 + 2*e1*e2*e3^4 -
    2*e1*e2*e3^3 - e2^4*e3^2 + 2*e2^3*e3^3 - e2^2*e3^4;
    
  elif D eq 12 then 
    // https://www.maths.usyd.edu.au/u/davidg/ThesisData/RosenhainHumbert/H12/h12.txt
    return e1^8*e2^4*e3^4 - 4*e1^8*e2^4*e3^3 + 6*e1^8*e2^4*e3^2 - 4*e1^8*e2^4*e3 +
    e1^8*e2^4 - 4*e1^7*e2^5*e3^4 - 16*e1^7*e2^5*e3^3 + 40*e1^7*e2^5*e3^2 -
    16*e1^7*e2^5*e3 - 4*e1^7*e2^5 + 160*e1^7*e2^4*e3^4 - 160*e1^7*e2^4*e3^3 -
    160*e1^7*e2^4*e3^2 + 160*e1^7*e2^4*e3 - 132*e1^7*e2^3*e3^5 -
    272*e1^7*e2^3*e3^4 + 808*e1^7*e2^3*e3^3 - 272*e1^7*e2^3*e3^2 -
    132*e1^7*e2^3*e3 + 384*e1^7*e2^2*e3^5 - 384*e1^7*e2^2*e3^4 -
    384*e1^7*e2^2*e3^3 + 384*e1^7*e2^2*e3^2 - 256*e1^7*e2*e3^5 +
    512*e1^7*e2*e3^4 - 256*e1^7*e2*e3^3 + 6*e1^6*e2^6*e3^4 + 40*e1^6*e2^6*e3^3 +
    164*e1^6*e2^6*e3^2 + 40*e1^6*e2^6*e3 + 6*e1^6*e2^6 - 160*e1^6*e2^5*e3^4 -
    352*e1^6*e2^5*e3^3 - 352*e1^6*e2^5*e3^2 - 160*e1^6*e2^5*e3 -
    272*e1^6*e2^4*e3^5 + 1344*e1^6*e2^4*e3^4 - 608*e1^6*e2^4*e3^3 +
    1344*e1^6*e2^4*e3^2 - 272*e1^6*e2^4*e3 + 384*e1^6*e2^3*e3^6 -
    416*e1^6*e2^3*e3^5 - 480*e1^6*e2^3*e3^4 - 480*e1^6*e2^3*e3^3 -
    416*e1^6*e2^3*e3^2 + 384*e1^6*e2^3*e3 - 762*e1^6*e2^2*e3^6 +
    1064*e1^6*e2^2*e3^5 - 348*e1^6*e2^2*e3^4 + 1064*e1^6*e2^2*e3^3 -
    762*e1^6*e2^2*e3^2 + 384*e1^6*e2*e3^6 - 384*e1^6*e2*e3^5 - 384*e1^6*e2*e3^4
    + 384*e1^6*e2*e3^3 - 4*e1^5*e2^7*e3^4 - 16*e1^5*e2^7*e3^3 +
    40*e1^5*e2^7*e3^2 - 16*e1^5*e2^7*e3 - 4*e1^5*e2^7 - 160*e1^5*e2^6*e3^4 -
    352*e1^5*e2^6*e3^3 - 352*e1^5*e2^6*e3^2 - 160*e1^5*e2^6*e3 +
    808*e1^5*e2^5*e3^5 - 608*e1^5*e2^5*e3^4 + 3696*e1^5*e2^5*e3^3 -
    608*e1^5*e2^5*e3^2 + 808*e1^5*e2^5*e3 - 384*e1^5*e2^4*e3^6 -
    480*e1^5*e2^4*e3^5 - 2208*e1^5*e2^4*e3^4 - 2208*e1^5*e2^4*e3^3 -
    480*e1^5*e2^4*e3^2 - 384*e1^5*e2^4*e3 - 256*e1^5*e2^3*e3^7 +
    1064*e1^5*e2^3*e3^6 - 608*e1^5*e2^3*e3^5 + 3696*e1^5*e2^3*e3^4 -
    608*e1^5*e2^3*e3^3 + 1064*e1^5*e2^3*e3^2 - 256*e1^5*e2^3*e3 +
    384*e1^5*e2^2*e3^7 - 416*e1^5*e2^2*e3^6 - 480*e1^5*e2^2*e3^5 -
    480*e1^5*e2^2*e3^4 - 416*e1^5*e2^2*e3^3 + 384*e1^5*e2^2*e3^2 -
    132*e1^5*e2*e3^7 - 272*e1^5*e2*e3^6 + 808*e1^5*e2*e3^5 - 272*e1^5*e2*e3^4 -
    132*e1^5*e2*e3^3 + e1^4*e2^8*e3^4 - 4*e1^4*e2^8*e3^3 + 6*e1^4*e2^8*e3^2 -
    4*e1^4*e2^8*e3 + e1^4*e2^8 + 160*e1^4*e2^7*e3^4 - 160*e1^4*e2^7*e3^3 -
    160*e1^4*e2^7*e3^2 + 160*e1^4*e2^7*e3 - 272*e1^4*e2^6*e3^5 +
    1344*e1^4*e2^6*e3^4 - 608*e1^4*e2^6*e3^3 + 1344*e1^4*e2^6*e3^2 -
    272*e1^4*e2^6*e3 - 384*e1^4*e2^5*e3^6 - 480*e1^4*e2^5*e3^5 -
    2208*e1^4*e2^5*e3^4 - 2208*e1^4*e2^5*e3^3 - 480*e1^4*e2^5*e3^2 -
    384*e1^4*e2^5*e3 + 512*e1^4*e2^4*e3^7 - 348*e1^4*e2^4*e3^6 +
    3696*e1^4*e2^4*e3^5 + 1496*e1^4*e2^4*e3^4 + 3696*e1^4*e2^4*e3^3 -
    348*e1^4*e2^4*e3^2 + 512*e1^4*e2^4*e3 - 384*e1^4*e2^3*e3^7 -
    480*e1^4*e2^3*e3^6 - 2208*e1^4*e2^3*e3^5 - 2208*e1^4*e2^3*e3^4 -
    480*e1^4*e2^3*e3^3 - 384*e1^4*e2^3*e3^2 - 272*e1^4*e2^2*e3^7 +
    1344*e1^4*e2^2*e3^6 - 608*e1^4*e2^2*e3^5 + 1344*e1^4*e2^2*e3^4 -
    272*e1^4*e2^2*e3^3 + 160*e1^4*e2*e3^7 - 160*e1^4*e2*e3^6 - 160*e1^4*e2*e3^5
    + 160*e1^4*e2*e3^4 + e1^4*e3^8 - 4*e1^4*e3^7 + 6*e1^4*e3^6 - 4*e1^4*e3^5 +
    e1^4*e3^4 - 132*e1^3*e2^7*e3^5 - 272*e1^3*e2^7*e3^4 + 808*e1^3*e2^7*e3^3 -
    272*e1^3*e2^7*e3^2 - 132*e1^3*e2^7*e3 + 384*e1^3*e2^6*e3^6 -
    416*e1^3*e2^6*e3^5 - 480*e1^3*e2^6*e3^4 - 480*e1^3*e2^6*e3^3 -
    416*e1^3*e2^6*e3^2 + 384*e1^3*e2^6*e3 - 256*e1^3*e2^5*e3^7 +
    1064*e1^3*e2^5*e3^6 - 608*e1^3*e2^5*e3^5 + 3696*e1^3*e2^5*e3^4 -
    608*e1^3*e2^5*e3^3 + 1064*e1^3*e2^5*e3^2 - 256*e1^3*e2^5*e3 -
    384*e1^3*e2^4*e3^7 - 480*e1^3*e2^4*e3^6 - 2208*e1^3*e2^4*e3^5 -
    2208*e1^3*e2^4*e3^4 - 480*e1^3*e2^4*e3^3 - 384*e1^3*e2^4*e3^2 +
    808*e1^3*e2^3*e3^7 - 608*e1^3*e2^3*e3^6 + 3696*e1^3*e2^3*e3^5 -
    608*e1^3*e2^3*e3^4 + 808*e1^3*e2^3*e3^3 - 160*e1^3*e2^2*e3^7 -
    352*e1^3*e2^2*e3^6 - 352*e1^3*e2^2*e3^5 - 160*e1^3*e2^2*e3^4 -
    4*e1^3*e2*e3^8 - 16*e1^3*e2*e3^7 + 40*e1^3*e2*e3^6 - 16*e1^3*e2*e3^5 -
    4*e1^3*e2*e3^4 + 384*e1^2*e2^7*e3^5 - 384*e1^2*e2^7*e3^4 -
    384*e1^2*e2^7*e3^3 + 384*e1^2*e2^7*e3^2 - 762*e1^2*e2^6*e3^6 +
    1064*e1^2*e2^6*e3^5 - 348*e1^2*e2^6*e3^4 + 1064*e1^2*e2^6*e3^3 -
    762*e1^2*e2^6*e3^2 + 384*e1^2*e2^5*e3^7 - 416*e1^2*e2^5*e3^6 -
    480*e1^2*e2^5*e3^5 - 480*e1^2*e2^5*e3^4 - 416*e1^2*e2^5*e3^3 +
    384*e1^2*e2^5*e3^2 - 272*e1^2*e2^4*e3^7 + 1344*e1^2*e2^4*e3^6 -
    608*e1^2*e2^4*e3^5 + 1344*e1^2*e2^4*e3^4 - 272*e1^2*e2^4*e3^3 -
    160*e1^2*e2^3*e3^7 - 352*e1^2*e2^3*e3^6 - 352*e1^2*e2^3*e3^5 -
    160*e1^2*e2^3*e3^4 + 6*e1^2*e2^2*e3^8 + 40*e1^2*e2^2*e3^7 +
    164*e1^2*e2^2*e3^6 + 40*e1^2*e2^2*e3^5 + 6*e1^2*e2^2*e3^4 - 256*e1*e2^7*e3^5
    + 512*e1*e2^7*e3^4 - 256*e1*e2^7*e3^3 + 384*e1*e2^6*e3^6 - 384*e1*e2^6*e3^5
    - 384*e1*e2^6*e3^4 + 384*e1*e2^6*e3^3 - 132*e1*e2^5*e3^7 - 272*e1*e2^5*e3^6
    + 808*e1*e2^5*e3^5 - 272*e1*e2^5*e3^4 - 132*e1*e2^5*e3^3 + 160*e1*e2^4*e3^7
    - 160*e1*e2^4*e3^6 - 160*e1*e2^4*e3^5 + 160*e1*e2^4*e3^4 - 4*e1*e2^3*e3^8 -
    16*e1*e2^3*e3^7 + 40*e1*e2^3*e3^6 - 16*e1*e2^3*e3^5 - 4*e1*e2^3*e3^4 +
    e2^4*e3^8 - 4*e2^4*e3^7 + 6*e2^4*e3^6 - 4*e2^4*e3^5 + e2^4*e3^4;
  end if;
end function;




/********************************************************************************
   COORDINATES OF ELKIES--KUMAR
********************************************************************************/

function GetIgusaClebsch(D : vars:=[])
  // Get the IC invariants of Elkies--Kumar for discriminant D
  if #vars gt 0 then
    g,h := Explode(vars);
    K := Parent(g);
  else
    K<g,h> := FunctionField(Rationals(), 2);
  end if;
  
  if D eq 5 then 
    II :=  [
      1*(2)^(1)*(3)^(1)*(4*g + 1)^(1),
      1*(3)^(2)*(g)^(2),
      1*(3)^(2)*(9*g^3 + 2*g^2 + 4*h)^(1),
      1*(2)^(2)*(h)^(2)
    ];
  elif D eq 8 then
    II := [
      -1*(2)^(2)*(8*g + 3*h - 2)^(1),
      1*(2)^(2)*(4*g^2 + 9*g*h + 4*g + 1)^(1),
      -1*(2)^(2)*(48*g^3 + 94*g^2*h + 40*g^2 + 36*g*h^2 - 35*g*h +
                  4*g + 4*h - 2)^(1),
      -1*(2)^(3)*(h)^(2)*(g)^(3)
    ];
  elif D eq 12 then 
    II := [
      -1*(2)^(3)*(3*g + 2*h^3 - 2*h^2 - 3*h + 3)/((h - 1)^(1)),
      1*(2)^(2)*(15*g*h + 9*g + h^4)^(1),
      -1*(2)^(2)*(102*g^2*h + 90*g^2 + 67*g*h^4 - 38*g*h^3 - 
      141*g*h^2 + 48*g*h + 72*g + 6*h^7 - 6*h^6 - 8*h^5 + 
      8*h^4)/((h - 1)^(1)),
      -1*(2)^(2)*(h - 1)^(1)*(g)^(3)
    ];
  elif D eq 13 then 
    II := [
      1*(2)^(3)*(4*g + 3*h^2 - 6*h + 1)^(1),
      1*(2)^(2)*(4*g^2 - 48*g*h - 4*g + 1)^(1),
      1*(2)^(3)*(24*g^3 + 52*g^2*h^2 - 228*g^2*h - 20*g^2 - 
      192*g*h^3 + 368*g*h^2 - 80*g*h + 2*g + 4*h^2 - 8*h + 1)^(1),
      1*(2)^(6)*(h)^(2)*(g)^(4)
    ];
  elif D eq 17 then 
    II := [
      1*(2)^(3)*(4*g^4 - 12*g^3 - 16*g^2*h - 23*g^2 - 40*g*h - 
      12*g + 48*h^2 - 16*h - 2)/((2*g + 1)^(2)),
      1*(2)^(2)*(g^4 + 4*g^3 - 8*g^2*h + 6*g^2 + 20*g*h + 4*g + 
      16*h^2 + 64*h + 1)^(1),
      1*(2)^(3)*(4*g^8 - 4*g^7 - 48*g^6*h - 91*g^6 + 104*g^5*h - 
      262*g^5 + 256*g^4*h^2 - 4*g^4*h - 361*g^4 - 480*g^3*h^2 - 
      1626*g^3*h - 280*g^3 - 768*g^2*h^3 - 1496*g^2*h^2 - 
      2160*g^2*h - 125*g^2 + 512*g*h^3 - 2640*g*h^2 - 986*g*h - 
      30*g + 1024*h^4 + 3776*h^3 - 1018*h^2 - 152*h - 3)/((2*g + 1)^(2)),
      1*(2)^(8)*(h)^(3)*(2*g + 1)^(2)
    ];
  end if;
  
  return II; 
end function;


function GetSatake(D : vars:=[])
  // Get the Satake invariants for Elkies--Kumar model of H_D
  if #vars gt 0 then
    g,h := Explode(vars);
    K := Parent(g);
  else
    K<g,h> := FunctionField(Rationals(), 2);
  end if;
  
  II := GetIgusaClebsch(D : vars:=vars);
  return SatakeFromIgusaClebsch(II);
end function;


function GetLambda_D(D : vars:=[])
  // Get the Elkies--Kumar lambda_D (in the notation of [CFM])
  if #vars gt 0 then
    g,h := Explode(vars);
    K := Parent(g);
  else
    K<g,h> := FunctionField(Rationals(), 2);
  end if;

  if D eq 5 then 
    return 2*(6250*h^2-4500*g^2*h-1350*g*h-108*h-972*g^5-324*g^4-27*g^3);
  elif D eq 8 then 
    return 2*(16*g*h^2+32*g^2*h-40*g*h-h+16*g^3+24*g^2+12*g+2);
  elif D eq 12 then 
    return (h-1)*(h+1)*(h^6-h^4-18*g*h^2+27*g^2+16*g);
  elif D eq 13 then 
    return (108*g*h^3-27*g^2*h^2-468*g*h^2+4*h^2+656*g^2*h+568*g*h-
            16*h-128*g^3+192*g^2-96*g+16);
  elif D eq 17 then
    return -(256*h^3-192*g^2*h^2-464*g*h^2-185*h^2+48*g^4*h-236*g^3*h-346*g^2*h
            -144*g*h-18*h-4*g^6-20*g^5-41*g^4-44*g^3-26*g^2-8*g-1);
  end if;
end function;


/********************************************************************************
   EQUATIONS FROM PROP A.6
********************************************************************************/

function RecallF_D(D : vars:=[])
  // Recall the polynomial F_D from Prop A.6
  if #vars gt 0 then
    g,h := Explode(vars);
    K := Parent(g);
  else
    K<g,h> := FunctionField(Rationals(), 2);
  end if;
  
  P<x> := PolynomialRing(K);
  
  if D eq 5 then 
    F := 2*x^5 - 3*g*x^4 - 4*h*x^2 + 8*h^2;
  elif D eq 8 then
    F := (x^2 - g*h)*(x^4 + 2*x^3 + (2*g + 1)*x^2 - g*h);
  elif D eq 12 then
    F := (x^2 - g*(h + 1))*(x^4 - 2*g*x^2  + 4*g^2*x - g^2*(h + 1)*(h - 1));
  elif D eq 13 then
    F := 2*x^5 - (2*g - 1)*x^4 + 2*g*h*x^3 + 2*g*h*x^2 + g^2*h^2;
  elif D eq 17 then
    F := 4*x^6 - 8*x^5 + 4*(g + 2)*x^4 - 4*(g + 1)*x^3 
         + (g^2 + 2*g - 4*h + 1)*x^2 + 4*h*x - h;
  end if;
         
  return F;
end function;

/********************************************************************************
   EQUATIONS FROM THEOREM A.2
********************************************************************************/

function RecallEquationHilbert(D : vars:=[])
  if D eq 8 then 
    if #vars eq 0 then 
      P<u,v,z> := PolynomialRing(Rationals(), 3);
    else
      assert #vars eq 3;
      u,v,z := Explode(vars);
    end if;

    f := z^2 - (u - 1)*(u - v - 1)*(u - v 
                   + 1)*(u + v + 1)*(u^2 + u*v + 2*u - v + 1);
    ret := [f];
    
  elif D eq 12 then
    if #vars eq 0 then 
      P<u,v,w,z> := PolynomialRing(Rationals(), 4);
    else
      assert #vars eq 4;
      u,v,w,z := Explode(vars);
    end if;
    f := w^2 - (u*v - v^2 - 1)*(u^2*v - u^2 - u*v + 2*u - v^2 - 1);
    g := z^2 - (u*v^2 + 2*u*v + u - 4*v^2 - 4)*(u^3 + 2*u^2*v - 6*u^2 
                              + u*v^2 - 2*u*v + 9*u - 4*v^2 - 4);
    ret := [f,g];

  elif D eq 13 then
    if #vars eq 0 then 
      P<u,v,w,z> := PolynomialRing(Rationals(), 4);
    else
      assert #vars eq 4; 
      u,v,w,z := Explode(vars);
    end if;
    
    _<x> := PolynomialRing(Parent(u+v+w+z));
    
    xi := (u + v + 1)*x^3 + (-u*v - u - v^2 - 2*v - 1)*x^2 + 
          (-u^2*v - u^2 - u*v^2 - u*v - u + v^2 + v)*x + u^2*v^2 + 2*u^2*v 
          + u^2 + u*v^3 + u*v^2 + u*v + u;
    
    // Use the squarefree part of the discriminant
    D := (4*u^5*v^3 + 12*u^5*v^2 + 12*u^5*v + 4*u^5 - 12*u^4*v^3 - 
      24*u^4*v^2 - 12*u^4*v - 8*u^3*v^5 - 12*u^3*v^4 + 16*u^3*v^3 + 16*u^3*v^2 - 
      12*u^3*v - 8*u^3 + 12*u^2*v^5 + u^2*v^4 - 26*u^2*v^3 + u^2*v^2 + 12*u^2*v + 
      4*u*v^7 - 6*u*v^5 + 2*u*v^4 + 2*u*v^3 - 6*u*v^2 + 4*u + v^6 - 2*v^4 + v^2);
    
    assert IsSquare(D*Discriminant(xi));
    
    ret := [Evaluate(xi, w), z^2 - D];    
    
  elif D eq 17 then
    if #vars eq 0 then 
      P<u,v,w,z> := PolynomialRing(Rationals(), 4);
    else
      assert #vars eq 4; 
      u,v,w,z := Explode(vars);
    end if;
    
    _<x> := PolynomialRing(Parent(u+v+w+z));
    
    xi := (u - 1)*(u + 2*v + 1)*x^3 + (2*u^2 + 7*u*v - 2*u 
          + 4*v^2 + v)*x^2 - (u + 2*v - 1)*(u*v - 2*u + v^2)*x -
          v*(u*v - 2*u + v^2);

    // Discriminant is squarefree except for a factor of 4
    D := (Discriminant(xi) div 4);
    
    ret := [Evaluate(xi, w), z^2 - D];
  end if;
  
  return ret;
end function;


function RecallWeierstrass(D, vars)
  // Recall the Weierstrass equation of the generic curve from 
  // Theorem A.2 

  if D eq 5 then 
    u,v := Explode(vars);
  elif D eq 8 then 
    // can either supply u,v or u,v,z but z plays no role here
    u,v := Explode(vars);
  elif D in [12, 17] then 
    // can either supply u,v or u,v,z but z plays no role here
    u,v := Explode(vars);
  elif D eq 13 then 
    u,v,w,z := Explode(vars);
  else
    assert 0 eq 1;
  end if;
  
  _<x> := PolynomialRing(Parent(u));

  if D eq 5 then 
    e1 := v*(u - 1)*(u^2 + v)/((u^2 - u + v)*(u*v + u - v));
    e2 := u^2*(u - 1)*(u^2 + v)/((u^2 - u + v)*(u^3 - u + v));
    e3 := (u - 1)^2*(u - v)*(u^2 + v)/(u*(u^2 - u + v)*(u^2 - u*v - u + 2*v));    
    
    f := x*(x - 1)*(x - e1)*(x - e2)*(x - e3);
    
  elif D eq 8 then 
    e1 := u^2;
    e2 := (-u^2*v + u*v^2 + u*v)/(u^2 + u*v + 2*u - v + 1);
    e3 := (-u^4 + u^3*v - u^3 + 2*u^2*v + u^2 + u*v + u)/(u^2*v + u*v^2 + 2*u*v - v^2
        + v);
    
    f := x*(x - 1)*(x - e1)*(x - e2)*(x - e3);
    
  elif D eq 12 then
    e1 := (u*v - v^2 - 1)*(u^3 + 2*u^2*v - 6*u^2 + u*v^2 - 2*u*v + 9*u - 4*v^2 - 
       4)/((u*v^2 + 2*u*v + u - 4*v^2 - 4)*(u^2*v - u^2 - u*v + 2*u - v^2 - 1));
    c1 := 2*(u^3*v + u^3 + u^2*v^3 - 4*u^2*v^2 - u^2*v - 6*u^2 + u*v^4 + 10*u*v^2 + 
       9*u - 4*v^4 - 8*v^2 - 4)/((u*v^2 + 2*u*v + u - 4*v^2 - 4)*(u^2*v - u^2 - u*v
       + 2*u - v^2 - 1));
    c2 := (u - v^2 - 1)^(2)*(u^3 + 2*u^2*v - 6*u^2 + u*v^2 - 2*u*v + 9*u - 4*v^2 - 
       4)/((u*v^2 + 2*u*v + u - 4*v^2 - 4)*(u^2*v - u^2 - u*v + 2*u - v^2 - 1)^(2));

    f := x*(x - 1)*(x - e1)*(x^2 + c1*x + c2);
    
  elif D eq 13 then 
    xi_prime := (u + v + 1) * (3*w^2 - 2*(v + 1)*w - u*(v + 1) + v);  
    
    a1 := w;
    a2 := (v + 1 - w + z/xi_prime)/2;
    a3 := (v + 1 - w - z/xi_prime)/2;
    
    e1 := v*a1*(u + v - 1)^2 / ((a1 - 1)*(u + v + 1)*(u*(v + 1) + v^2 + 1 - 2*a1));

    e2 := (a1 + a3)^2*(a3 - 1)^2 / ((a1 + a3 - 1)^2*(u*(v + 1) + v^2 - a1^2));

    e3 := 1 - a2*(u - v + 1)^2 / ((a2 - v)*(u + v + 1)*
                                  (u*(v + 1) + v^2 + 1 - 2*v*a2));
    
    f := x*(x - 1)*(x - e1)*(x - e2)*(x - e3);      
    
  elif D eq 17 then
     c0 := (u)*(u - 1)^(4)*(u + 2*v + 1)^(3); 
     c1 := -(u - 1)^(2)*(u + v + 1)*(u + 2*v + 1)^(2)*(u^3*v^2 - 2*u^3*v 
           + 3*u^3 + 5*u^2*v^3 - 4*u^2*v^2 + 3*u^2*v - 6*u^2 + 8*u*v^4 
           + 3*u*v^3 - 5*u*v^2 - u*v + 3*u + 4*v^5 + 8*v^4 + 4*v^3);
     c2 := (u + v + 1)^(2)*(u + 2*v + 1)*(2*u^5*v^2 - 4*u^5*v + 3*u^5 
           + 12*u^4*v^3 - 16*u^4*v^2 + 14*u^4*v - 12*u^4 + 26*u^3*v^4 
           - 16*u^3*v^3 + 15*u^3*v^2 - 18*u^3*v + 18*u^3 + 24*u^2*v^5 
           + 4*u^2*v^4 + 4*u^2*v^3 + 10*u^2*v^2 + 10*u^2*v - 12*u^2 +
           8*u*v^6 + 16*u*v^5 + 10*u*v^4 - 8*u*v^3 - 11*u*v^2 - 2*u*v 
           + 3*u + 8*v^6 + 24*v^5 + 24*v^4 + 8*v^3);
     c3 := -(u + v + 1)^(3)*(u*v - u + v^2 + 2*v + 1)^(2)*(u^3 + 5*u^2*v 
          - 2*u^2 + 8*u*v^2 - 5*u*v + u + 4*v^3);
     
     f := x*(x - 1)*(c0*x^3 + c1*x^2 + c2*x + c3);
  end if;
  
  return f;    
end function;


function RecallWeierstrassYw(D : vars:=[])
  // Recall the Weierstrass equation for the generic curve over Y_{D,w} of 
  // Jacobians with RM by the order of discriminant D and a rational Weierstrass
  // point
  if #vars eq 0 then
    KK<a,b> := FunctionField(Rationals(), 2);
  else
    assert #vars eq 2;
    a,b := Explode(vars);
  end if;
  _<x> := PolynomialRing(Parent(a+b));
  
  if D eq 5 then 
    // DUE TO MESTRE / WILSON
    f := x*(x^5  + (a - 3)*x^4 + (-a + b + 3)*x^3 + (a^2 - a - 2*b - 1)*x^2 + b*x + a);

  elif D eq 13 then 
    // This work
    c0 := 2*(b^2 + 2*b + 2);
    c1 := a^3 + (-2*b^2 + 5*b + 8)*a^2 + (-8*b^3 - 22*b^2 - 10*b - 18)*a + 16*b^4 + 
        20*b^3 + 6*b^2 - 46*b - 48;
    c2 := -4*(a^4 + (-2*b^2 + 8*b + 12)*a^3 + (-18*b^3 - 22*b^2 + 28*b + 16)*a^2 + (8*b^5
        + 16*b^4 - 24*b^3 - 12*b^2 - 16*b - 40)*a - 8*b^6 + 8*b^5 + 30*b^4 + 
        40*b^3 - 24*b^2 - 128*b - 92);
    c3 := 2*(3*a^5 + (-6*b^2 + 33*b + 48)*a^4 + (-84*b^3 - 50*b^2 + 248*b + 176)*a^3 + 
        (48*b^5 - 52*b^4 - 430*b^3 - 8*b^2 + 496*b + 176)*a^2 + (48*b^6 + 
        272*b^5 - 44*b^4 - 420*b^3 - 232*b^2 - 360*b - 364)*a - 96*b^7 - 112*b^6
        + 152*b^5 + 524*b^4 + 632*b^3 - 256*b^2 - 1076*b - 672);
    c4 := -2*(2*a^6 + (-4*b^2 + 28*b + 40)*a^5 + (-76*b^3 - 7*b^2 + 318*b + 230)*a^4 + 
        (48*b^5 - 168*b^4 - 628*b^3 + 264*b^2 + 1256*b + 608)*a^3 + (144*b^6 + 
        304*b^5 - 996*b^4 - 1580*b^3 + 740*b^2 + 1824*b + 624)*a^2 + (544*b^6 + 
        512*b^5 - 1176*b^4 - 1368*b^3 - 208*b^2 - 128*b - 352)*a - 192*b^8 - 
        384*b^7 + 288*b^6 + 1504*b^5 + 1908*b^4 + 144*b^3 - 2964*b^2 - 3704*b - 
        1672);
    c5 := (a^3 + (-2*b^2 + 5*b + 8)*a^2 + (-8*b^3 - 2*b^2 + 30*b + 22)*a - 8*b^4 - 
          16*b^3 + 14*b^2 + 42*b + 16)*
        (a^4 + (12*b + 16)*a^3 + (-16*b^3 - 8*b^2 + 52*b + 36)*a^2 + (-16*b^4 - 
          72*b^3 + 24*b^2 + 120*b + 96)*a + 32*b^5 + 16*b^4 - 40*b^3 - 84*b^2 - 
          56*b - 12);
    
    f := c0*x^5 + c1*x^4 + c2*x^3 + c3*x^2 + c4*x + c5;    
  end if;
  
  return f;
end function;


