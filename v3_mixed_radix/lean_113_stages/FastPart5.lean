import SeedPart5
namespace Erdos169F3
theorem fastGroup5 : fastSeed 13 27 10 = 17609833199124578720 := by
  exact (seed_fast_eq 13 27 10).symm.trans seedNode_3_5
end Erdos169F3
