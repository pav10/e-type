# Verify the character entries used by verify_k2.py with GAP and CTblLib.
LoadPackage("ctbllib");;
tbl:=CharacterTable("L2(8)");;
ord:=OrdersClassRepresentatives(tbl);;
chars:=Irr(tbl);;
if ord<>[1,2,3,7,7,7,9,9,9] then Error("class order");fi;
if ValuesOfClassFunction(chars[2])<>[7,-1,-2,0,0,0,1,1,1] then Error("rational seven");fi;
for i in [3..5] do
    v:=ValuesOfClassFunction(chars[i]);;
    if v{[1..6]}<>[7,-1,1,0,0,0] then Error("seven character");fi;
    if Set(v{[7..9]})<>Set([1,2,4],j->-E(9)^j-E(9)^(-j)) then Error("order nine");fi;
od;
for i in [7..9] do
    v:=ValuesOfClassFunction(chars[i]);;
    if v[1]<>9 or v[2]<>1 or v[4]+v[5]+v[6]<>-1 then Error("nine character");fi;
od;
Print("Degree-seven and degree-nine data confirmed.\n");
QUIT;
