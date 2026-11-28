import Std

namespace MomentumWitness

set_option maxRecDepth 100000
set_option maxHeartbeats 0

structure State where
  wx : Int
  wy : Int
  ux : Int
  uy : Int
  den : Int
  positive : Nat

def start : State := ⟨1, 0, 1, 0, 1, 0⟩

def factor (finite : Bool) : Int := if finite then 64 else 1
def shadow (finite : Bool) (z : State) : Int × Int × Int × Int :=
  let s := 3*z.wx+4*z.wy
  let t := if s ≥ 0 then s else 8*s
  let m := factor finite
  let Y := if finite then 400*z.wy-8*t else 0
  (m*(400*z.wx-6*t), Y, m*3*t, m*(400*z.wy-4*t)-Y)

def step (finite : Bool) (k : Nat) (z : State) : State :=
  let (_, _, dx, dy) := shadow finite z
  let h := 25600 * factor finite
  let x := h*z.wx-dx
  let y := h*z.wy-dy
  let i := (k : Int)
  ⟨(2*i+3)*x-i*h*z.ux, (2*i+3)*y-i*h*z.uy,
    (i+3)*x, (i+3)*y, (i+3)*h*z.den,
    if 3*z.wx+4*z.wy ≥ 0 then z.positive+1 else z.positive⟩

def iter (finite : Bool) : Nat → State
  | 0 => start
  | n + 1 => step finite (n+1) (iter finite n)

def checkTerminal (finite : Bool) (n count lo hi : Nat) : Bool :=
  let z := iter finite (n-1)
  let (x, y, _, _) := shadow finite z
  let s := 3*x+4*y
  let h := 400 * factor finite * z.den
  let divf : Int := if s ≥ 0 then 15 else 1
  let k : Int := n
  let K : Int := if finite then 63 else 0
  let num := (s*s+25*divf*K*y*y)*(512+k*k+7*k-8)
  let den := 6400*divf*h*h
  let branches := if 3*z.wx+4*z.wy ≥ 0 then z.positive+1 else z.positive
  decide (h > 0 ∧ branches = count ∧ (lo : Int)*den < 100000000*num ∧
            100000000*num < (hi : Int)*den)

theorem indicator_bound : checkTerminal false 1600 1247 219213505 219213506 = true := by decide
theorem finite_bound : checkTerminal true 1600 1241 200313181 200313182 = true := by decide

#print axioms indicator_bound
#print axioms finite_bound

end MomentumWitness
