import SeedPart7
namespace Erdos169F3
theorem fastGroup7 : fastSeed 13 27 13 = 15397057268433826820 := by
  exact (seed_fast_eq 13 27 13).symm.trans seedNode_3_7
end Erdos169F3
