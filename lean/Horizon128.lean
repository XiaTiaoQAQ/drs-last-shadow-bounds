import Std

set_option maxRecDepth 65536

set_option maxHeartbeats 0

namespace Silver128

structure Z where
  a : Int
  b : Int
  deriving DecidableEq, Inhabited, Repr

def rawW : List (List Int) := [[5112055510, -2373639969, 728310062, -2387363574, -223759749, 693633724, 1424712331, 238450122], [365845076, -4182824364, 1427499224, 1732940540, -505083867, 720557204, 1209923810, 24029045], [67658401, -2234245694, 1104508819, -919727468, -744737900, 818131634, 813748583, 674616051], [681806854, -92771797, 383787498, -590145910, -989570233, -1192437331, -3958925126, 242389824], [-526433528, -370256704, 29392461, -121969627, -1204468353, -249877767, -2337570767, 386658349], [266899701, -382670554, -147265000, 680612308, -1392980378, 430837071, -4060529, 1015413226]]

def rawP : List (List Int) := [[218821398, 937485914, -346609086, -598427909, 0, 22010262, -10095348, -32673949], [3969459, 18619932, -16164433, 27487283, -17559977, 104978269, 133422643, -126036333], [-18568471, -69731307, -26335557, 56532489, 9282847, 206993821, 538765623, -125335791], [1054656, -6725330, 8289615, -21097139, -5554803, 36191312, -23809453, -62617543], [-68493570, 47490393, 85166530, -267964820, 1461555, 78523052, -75594363, -152250038], [11021409, 32025953, 5148725, -30960364, -63966023, 60315063, -18248464, 9929658], [31712600, 24806639, 8297757, -17421994, -364406975, 12595965, 31111139, -15926622], [28306, -87244, 61344, -2742, -84911805, 10598, 51654, -70263]]

def rawA : List Int := [300000, 431546238, 300000, 58174691, 270770480, 367494839, 131585625, 39805088]

def rawB : List Int := [145944292448, 38372768937, 28697246056, 5513453518, 30954019558, 8398254753, 4384170655, 300000]

def coordinateDen : Int := 10000000000

def heightDen : Int := 1000000000000

def iz (a : Int) : Z := ⟨a,0⟩
def add (x y : Z) : Z := ⟨x.a+y.a,x.b+y.b⟩
def sub (x y : Z) : Z := ⟨x.a-y.a,x.b-y.b⟩
def mul (x y : Z) : Z := ⟨x.a*y.a+2*x.b*y.b,x.a*y.b+x.b*y.a⟩
def sc (a : Int) (x : Z) : Z := ⟨a*x.a,a*x.b⟩
def divi (x : Z) (i : Int) : Z := ⟨x.a/i,x.b/i⟩
def zp (x : Z) : Nat → Z | 0 => iz 1 | n+1 => mul x (zp x n)
def pos (x : Z) : Bool :=
  if x.a ≥ 0 then
    if x.b ≥ 0 then decide (x.a+x.b>0) else decide (x.a*x.a>2*x.b*x.b)
  else decide (x.b>0 ∧ 2*x.b*x.b>x.a*x.a)
def nn (x : Z) : Bool := pos x || x==iz 0
def rho : Z := ⟨1,1⟩
def M : Int := 1800*coordinateDen
abbrev V := List Z
def vm (a : Z) (v : V) : V := v.map (mul a)
def vs (u v : V) : V := (u.zip v).map fun (x,y) => sub x y
def vd (v : V) (d : Int) : V := v.map fun z => divi z d
def exactDiv (v : V) (d : Int) := v.all fun z => z.a%d==0 && z.b%d==0
def dot (u v : V) : Z := (u.zip v).foldl (fun accum (x,y) => add accum (mul x y)) (iz 0)
def input (v : List Int) : V := v.map fun z => iz (1800*z)
def axis (j : Nat) : V := (List.range 8).map fun i => if i==j then iz M else iz 0
def W := [axis 0] ++ (rawW.map input) ++ [vd (vm (iz (-17)) (axis 4)) 200]
def P := rawP.map input
-- Twice the inverses of sqrt(2), 2, and 2+sqrt(2).
def inv2 (i : Nat) : Z := if i%2==0 then ⟨0,1⟩ else if i==3 then ⟨2,-1⟩ else iz 1
def D (i : Nat) : V := if i==7 then vd (vm (iz 9) W[7]!) 10
  else vd (vm (inv2 i) (vs W[i]! W[i+1]!)) 2
structure Row where
 z : V
 p : V
 v : Z
 c : Z
 deriving Inhabited
def table (f : Bool) := (List.range 8).map fun i => Id.run do
 let x := vs W[i]! P[i]!
 let y := vs x (D i)
 let z := if f then vs x (vd (vm (iz 5) P[i]!) 9) else y
 let p := if f then P[i]! else vs (D i) P[i]!
 let v := iz (M*M*(if f then rawA[i]! else rawB[i]!))
 return (⟨z,p,v,sub (sc heightDen (dot p z)) v⟩ : Row)
def eta (j : Nat) : Z := sc 17 (sub (sc 9 (zp rho (j+2))) (iz 1))
def H : Int := 2000
def geometry : Bool :=
 coordinateDen>0 && heightDen>0 && rawW.length==6 && rawP.length==8 &&
 rawA.length==8 && rawB.length==8 && (rawW++rawP).all (fun v => v.length==8) &&
 exactDiv (vm (iz (-17)) (axis 4)) 200 && exactDiv (vm (iz 9) W[7]!) 10 &&
 (List.range 7).all (fun i => exactDiv (vm (inv2 i) (vs W[i]! W[i+1]!)) 2) &&
 P.all (fun p => exactDiv (vm (iz 5) p) 9) && (List.range 4).all (fun i => pos (eta i))
def localChecks (f : Bool) : Bool := Id.run do
 let tab := table f
 return tab.all fun s => pos s.v && pos s.c && tab.all fun t =>
  let fr := sc heightDen (dot (s.p.drop 4) (t.z.take 4))
  let bk := sc heightDen (dot (s.p.take 4) (t.z.drop 4))
  nn (sub (add s.c t.v) (sc heightDen (dot s.p t.z))) &&
   (List.range 3).all fun j =>
     let a := eta j
     let aa := mul a a
     nn (sub (add (sc (H*H) s.c) (mul aa t.v)) (sc H (mul a fr))) &&
     nn (sub (add (mul aa s.c) (sc (H*H) t.v)) (sc H (mul a bk)))
def suffixChecks : Bool := Id.run do
 let r := eta 3
 let rate := mul r (zp ⟨-1,1⟩ 6)
 let h := 2*H
 let fs := (table true).all fun s =>
   [r,sc 2 r].all fun z => nn (sub (sc h s.c) (sc (heightDen*M) (mul z s.p[4]!)))
 let gs := (table false).all fun s =>
   nn (sub (sc h s.v) (sc (heightDen*M) (mul rate s.z[4]!))) &&
   [r,sub (sc 2 r) rate].all fun z =>
     nn (sub (add (sc (h*h) s.c) (sc (heightDen*M*M) (mul z rate)))
        (sc (heightDen*M*h) (mul z s.p[4]!)))
 return fs && gs
def ratioCheck : Bool := Id.run do
 let num := mul (zp (eta 0) 4) (mul (zp (eta 1) 2) (mul (eta 2) (eta 3)))
 let left := sc 1000000000 (mul rho (mul num num))
 let denom := H^16
 return pos (sub left (iz (1107571151*denom))) && pos (sub (iz (1107571152*denom)) left)
theorem exact_geometry : geometry = true := by decide
theorem first_supports : localChecks true = true := by decide
theorem second_supports : localChecks false = true := by decide
theorem affine_suffix : suffixChecks = true := by decide
theorem ratio_interval : ratioCheck = true := by decide
#print axioms exact_geometry
#print axioms first_supports
#print axioms second_supports
#print axioms affine_suffix
#print axioms ratio_interval
end Silver128
