import Std

set_option maxRecDepth 65536

set_option maxHeartbeats 0

namespace SilverExtension

structure Z where
  a : Int
  b : Int
  deriving DecidableEq, Inhabited, Repr

def denG : Int := 1000000000000

def gBase : List Z := [⟨1000000000000, 0⟩, ⟨267071628116, 0⟩, ⟨-154769197308, 0⟩, ⟨14047567803, 0⟩, ⟨-126349998611, 0⟩, ⟨12498247611, 0⟩, ⟨4606215698, 0⟩, ⟨9929988297, 0⟩, ⟨-176887, 0⟩, ⟨9930047131, 0⟩, ⟨-23198369877, 0⟩, ⟨4591684800944, -3124476783676⟩, ⟨-39587789, 0⟩, ⟨-3269613360887, 2281119195919⟩, ⟨-19995643153, 0⟩, ⟨2162298191, 0⟩, ⟨-4085454137, 0⟩, ⟨1188537431, 0⟩, ⟨-870704043, 0⟩, ⟨1386437909, 0⟩, ⟨-6536186947, 0⟩, ⟨95030374570, 0⟩, ⟨-18614381, 0⟩, ⟨-11505835032, 0⟩, ⟨-5539300661, 0⟩, ⟨-1829842995, 0⟩, ⟨-2307466174, 0⟩, ⟨-1037638885, 0⟩, ⟨-1936165008, 0⟩, ⟨2719569694, 0⟩, ⟨2920232738231, -2000000000000⟩, ⟨3434928, 0⟩, ⟨-9672459457, 0⟩, ⟨-711448075, 0⟩, ⟨161050500, 0⟩, ⟨-190292758, 0⟩, ⟨1085934732, 0⟩, ⟨-350642872, 0⟩, ⟨79767261769, 0⟩, ⟨-3172253879, 0⟩, ⟨-7630384381, 0⟩, ⟨-1612415338, 0⟩, ⟨-35224405, 0⟩, ⟨-1397180608, 0⟩, ⟨3565205796, 0⟩, ⟨1725811589, 0⟩, ⟨630910615, 0⟩, ⟨240111528, 0⟩, ⟨99776247, 0⟩, ⟨85460275, 0⟩, ⟨-260361383, 0⟩, ⟨1171888932, 0⟩, ⟨163183193, 0⟩, ⟨90207828, 0⟩, ⟨96806806, 0⟩, ⟨-131164085, 0⟩, ⟨126936532, 0⟩, ⟨18444076, 0⟩, ⟨113456389, 0⟩, ⟨-224403361, 0⟩, ⟨20985695, 0⟩, ⟨7809239, 0⟩, ⟨10270339, 0⟩, ⟨117046466, 0⟩, ⟨-227181404, 0⟩, ⟨550968789, 0⟩]

def gLin : List Z := [⟨0, 0⟩, ⟨2824090562, 0⟩, ⟨3302854200, 0⟩, ⟨-115550501, 0⟩, ⟨3121657414, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨1153610094, 0⟩, ⟨0, 0⟩, ⟨3166447902, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨1153610094, 0⟩, ⟨0, 0⟩, ⟨3166447902, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨1903683540, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨1903683540, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩, ⟨0, 0⟩]

def aBase : List Z := [⟨9599628297, 0⟩, ⟨2077089, 0⟩, ⟨2060844, 0⟩]

def bLin : List Z := [⟨-12825564977, 0⟩, ⟨-526791010, 0⟩, ⟨-4066509302, 0⟩, ⟨2060910, 0⟩]

def bernInv : List (List Int) := [[240, 0, 0, 0, 0, 0], [-308, 1200, -1200, 800, -300, 48], [269, -1450, 2950, -2300, 925, -154], [-154, 925, -2300, 2950, -1450, 269], [48, -300, 800, -1200, 1200, -308], [0, 0, 0, 0, 0, 240]]

def bernDen : Int := 240

def change0 : List (List Int) := [[100000000, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [-83754811, 313604301, 0, 0, 0, 0, 0, 0, 0, 0, 0], [112958212, -174275511, 429117476, 0, 0, 0, 0, 0, 0, 0, 0], [-97976960, 253214948, -159383367, 404539507, 0, 0, 0, 0, 0, 0, 0], [253049298, -377433167, 483215978, -217990699, 588828023, 0, 0, 0, 0, 0, 0], [-3661323684, 8352538574, 300810324, 15716464807, 559804436, 106183443213, 0, 0, 0, 0, 0], [2707045459, 276821135, 8345911883, 529086030, 15701500998, -106117525, 106050633493, 0, 0, 0, 0], [-1528187871, 1860996430, 112246360, 846849739, 203535783, -768052134, -116985608, 108006122918, 0, 0, 0], [368948188, 105924677, 1863795181, 204318345, 848026705, -71876648, -803322131, 11695147, 108025250896, 0, 0], [-1336042747, 1059499188, 27344837, -584641720, 52139097, -130492583, 118887725, -140234877, 49055814, 108215914057, 0], [2600900276, 12512776, 1075740801, 26115549, -559638704, 62341839, -56007297, 8891170, -47001579, 124796845, 108226417825]]

def change1 : List (List Int) := [[100000000, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], [-83755018, 313604410, 0, 0, 0, 0, 0, 0, 0, 0, 0], [112957443, -174274461, 429115517, 0, 0, 0, 0, 0, 0, 0, 0], [-97974347, 253208360, -159378046, 404535318, 0, 0, 0, 0, 0, 0, 0], [253029418, -377399527, 483173400, -217968109, 588800242, 0, 0, 0, 0, 0, 0], [-3617731056, 8253182555, 297780936, 15530123399, 553590257, 104927373244, 0, 0, 0, 0, 0], [2650559767, 292217461, 8199211485, 556779437, 15426704935, 142143031, 104192609036, 0, 0, 0, 0], [-1517089406, 1845323584, 124265211, 817329073, 226091791, -972947083, 42235985, 108009977221, 0, 0, 0], [357499650, 105155896, 1829139497, 202342643, 783512148, -71106792, -1237166803, 27160301, 108002094172, 0, 0], [-1332922791, 1063004150, 42150954, -578977674, 79453510, -99953188, 300432263, -112990367, 69859829, 108227793342, 0], [2593020098, 626404, 1035859249, 4747495, -633117892, -63243992, -543822066, -21647025, -99567511, 110170456, 108219387250]]

def iz (a : Int) : Z := ⟨a,0⟩
def add (x y : Z) : Z := ⟨x.a+y.a,x.b+y.b⟩
def sub (x y : Z) : Z := ⟨x.a-y.a,x.b-y.b⟩
def mul (x y : Z) : Z := ⟨x.a*y.a+2*x.b*y.b,x.a*y.b+x.b*y.a⟩
def sc (a : Int) (x : Z) : Z := ⟨a*x.a,a*x.b⟩
def divi (x : Z) (d : Int) : Z := ⟨x.a/d,x.b/d⟩

-- Positivity in the positive real embedding of Z[sqrt(2)].
def pos (x : Z) : Bool :=
  if x.a ≥ 0 then
    if x.b ≥ 0 then decide (x.a+x.b>0) else decide (x.a*x.a>2*x.b*x.b)
  else decide (x.b>0 ∧ 2*x.b*x.b>x.a*x.a)
def nonneg (x : Z) : Bool := pos x || x == iz 0
def zsum (l : List Z) := l.foldl add (iz 0)
def dt : Int := 25000
def M : Int := 2*100000000*2000*dt*dt
def heightUnit : Int := M*M*dt*denG
def rho : Z := ⟨1,1⟩
def a0 : Z := ⟨3,-2⟩

def gram (j i k : Nat) : Z :=
  let lo := min i k
  let hi := max i k
  let id := lo*(23-lo)/2 + hi-lo
  add (sc dt (gBase[id]!)) (sc j (gLin[id]!))
abbrev V := List (Nat × Z)
def vm (r : Z) (v : V) : V := v.map fun (i,c) => (i,mul r c)
def vf (n d : Int) (v : V) : V := v.map fun (i,c) => (i,divi (sc n c) d)
def vs (a b : V) : V := a ++ vm (iz (-1)) b
def e (i : Nat) : V := [(i,iz M)]
def pair (i : Nat) : V := e i ++ e (12+i)
def shifted (v : V) : V := v.map fun (i,c) => (i+11,c)
def inner (j : Nat) (u v : V) : Z :=
  zsum (u.flatMap fun (i,a) => v.map fun (k,b) =>
    if i/11 == k/11 then mul (mul a b) (gram j (i%11) (k%11)) else iz 0)

def tip : V := vm (sc (-1) a0) (e 11)
def states (j : Nat) : List V :=
  [e 0,pair 1,pair 3,vf (2000*dt+4*(j:Int)) (2000*dt) tip]
def shapes (j : Nat) : List V :=
  [pair 5,pair 7,pair 9,vf j (100000000*dt) tip]
def residuals (j : Nat) : List V :=
  let w := states j
  let odd := fun (v : V) => vf 1 2 (vm ⟨0,1⟩ v)
  [odd (vs w[0]! w[1]!),vf 1 2 (vs w[1]! w[2]!),odd (vs w[2]! w[3]!),
   vf (2000*dt+3*(j:Int)) (2000*dt) tip]
def etaNum (j : Nat) :=
  mul a0 (sub (sc (2000*dt+3*(j:Int)) rho) (iz j))
structure Row where
  z : V
  p : V
  v : Z
  c : Z
  deriving Inhabited
def rows (j : Nat) (first : Bool) : List Row := Id.run do
  let w := states j
  let hh := shapes j
  let dd := residuals j
  let w0 := states 0
  let d0 := residuals 0
  return (List.range 4).map fun i => Id.run do
    let p := hh[i]!
    let d := dd[i]!
    let z := if first then vs w[i]! (vf (dt+(j:Int)) dt p)
             else vs (vs w[i]! (vf j dt p)) d
    let slope := if first then p else vs d (vf j dt p)
    let value := if first then
        if i<3 then sc (M*M*dt) (aBase[i]!)
        else sc (heightUnit*(j:Int)/(2*dt*100000000)) (mul a0 a0)
      else add (inner 0 d0[i]! (vs w0[i]! d0[i]!)) (sc (M*M*(j:Int)) (bLin[i]!))
    return ⟨z,slope,value,sub (inner j slope z) value⟩
def gaps (j : Nat) (first : Bool) : List Z := Id.run do
  let t := rows j first
  return (List.range 4).flatMap fun i => Id.run do
    let s := t[i]!
    return [s.v,s.c] ++ (List.range 4).flatMap fun k => Id.run do
      let u := t[k]!
      let own := if i==k then [] else [sub (add s.c u.v) (inner j s.p u.z)]
      let forward := sub (mul (etaNum j) u.v) (sc (2000*dt) (inner j s.p (shifted u.z)))
      let backward := sc (-1) (inner j (shifted s.p) u.z)
      return own ++ [forward,backward]
def coefficients (samples : List Z) : List Z :=
  bernInv.map fun row => zsum ((row.zip samples).map fun (c,v) => sc c v)
def binom5 : List Int := [1,5,10,10,5,1]
def basisNumerator (i j : Nat) : Int := binom5[j]!*(i:Int)^j*((5-i:Nat):Int)^(5-j)
def inverseCheck : Bool :=
  (List.range 6).all fun i => (List.range 6).all fun j =>
    let sum := (List.range 6).foldl (fun (a : Int) k => a+bernInv[i]![k]!*basisNumerator k j) 0
    sum == (if i==j then bernDen*3125 else 0)
def polynomialCheck (first : Bool) : Bool := Id.run do
  let values := (List.range 6).map fun i => gaps i first
  return (List.range 52).all fun k =>
    let bb := coefficients (values.map fun row => row[k]!)
    let strict := bb.all nonneg && pos bb[5]!
    -- The first two of the thirteen gaps per source are value and cost.
    strict || ((k%13 ≥ 2) && bb.all (fun x => x==iz 0))
def congruence (j : Nat) (c : List (List Int)) : List (List Z) := Id.run do
  let ix := List.range 11
  let left := ix.map fun i => ix.map fun k =>
    zsum (ix.map fun h => sc c[i]![h]! (gram j h k))
  return ix.map fun i => ix.map fun k =>
    zsum (ix.map fun h => sc c[k]![h]! left[i]![h]!)
def dominant (a : List (List Z)) : Bool :=
  (List.range 11).all fun i =>
    let other := (List.range 11).map fun j =>
      if i==j then iz 0 else if pos a[i]![j]! then a[i]![j]! else sc (-1) a[i]![j]!
    pos (sub a[i]![i]! (zsum other))

def integral (n d : Int) (v : V) : Bool :=
  v.all fun (_,c) => decide ((c.a*n)%d=0 ∧ (c.b*n)%d=0)
def scalesExact : Bool :=
  denG>0 && bernDen>0 && gBase.length==66 && gLin.length==66 &&
  (gBase[0]!) == iz denG && (gLin[0]!) == iz 0 &&
  (List.range 6).all fun j =>
    let hh := shapes j
    let w := states j
    integral (2000*dt+4*(j:Int)) (2000*dt) tip &&
    integral (2000*dt+3*(j:Int)) (2000*dt) tip &&
    integral j (100000000*dt) tip &&
    heightUnit*(j:Int)%(2*dt*100000000)==0 &&
    (List.range 4).all (fun i => integral j dt hh[i]! && integral (dt+(j:Int)) dt hh[i]!) &&
    integral 1 2 (vm ⟨0,1⟩ (vs w[0]! w[1]!)) &&
    integral 1 2 (vs w[1]! w[2]!) &&
    integral 1 2 (vm ⟨0,1⟩ (vs w[2]! w[3]!))
theorem exact_scaling : scalesExact = true := by decide
theorem seam_margin : pos ⟨2,-1⟩ = true := by decide
#print axioms exact_scaling
#print axioms seam_margin
theorem bernstein_inverse : inverseCheck = true := by decide
theorem first_supports : polynomialCheck true = true := by decide
theorem second_supports : polynomialCheck false = true := by decide
theorem gram_left : dominant (congruence 0 change0) = true := by decide
theorem gram_right : dominant (congruence 5 change1) = true := by decide

#print axioms bernstein_inverse
#print axioms first_supports
#print axioms second_supports
#print axioms gram_left
#print axioms gram_right
end SilverExtension
