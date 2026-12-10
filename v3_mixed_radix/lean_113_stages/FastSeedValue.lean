import Table
import FastPart0
import FastPart1
import FastPart2
import FastPart3
import FastPart4
import FastPart5
import FastPart6
import FastPart7
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
private lemma fast_step (k m v : ℕ) : fastSeed (k+1) m v = fastSeed k (m*3) v + fastSeed k (m*3) (v+m) := rfl
theorem seedNode_2_0 : fastSeed 14 9 0 = 128342816177631763132 := (fast_step 13 9 0).trans (congrArg₂ Nat.add seedNode_3_0 seedNode_3_1)
theorem seedNode_2_1 : fastSeed 14 9 3 = 50327605656306833194 := (fast_step 13 9 3).trans (congrArg₂ Nat.add seedNode_3_2 seedNode_3_3)
theorem seedNode_1_0 : fastSeed 15 3 0 = 178670421833938596326 := (fast_step 14 3 0).trans (congrArg₂ Nat.add seedNode_2_0 seedNode_2_1)
theorem seedNode_2_2 : fastSeed 14 9 1 = 77185448301111591914 := (fast_step 13 9 1).trans (congrArg₂ Nat.add seedNode_3_4 fastGroup5)
theorem seedNode_2_3 : fastSeed 14 9 4 = 44565125395443951688 := (fast_step 13 9 4).trans (congrArg₂ Nat.add fastGroup6 fastGroup7)
theorem seedNode_1_1 : fastSeed 15 3 1 = 121750573696555543602 := (fast_step 14 3 1).trans (congrArg₂ Nat.add seedNode_2_2 seedNode_2_3)
theorem seedNode_0_0 : fastSeed 16 1 0 = 300420995530494139928 := (fast_step 15 1 0).trans (congrArg₂ Nat.add seedNode_1_0 seedNode_1_1)
theorem lower_Z0 : winZ0.lower = 300420995530494139928 := (seed_fast_eq 16 1 0).trans seedNode_0_0
#print axioms lower_Z0
end Erdos169F3
