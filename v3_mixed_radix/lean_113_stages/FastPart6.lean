import SeedPart6
namespace Erdos169F3
theorem fastGroup6 : fastSeed 13 27 4 = 29168068127010124868 := by
  exact (seed_fast_eq 13 27 4).symm.trans seedNode_3_6
end Erdos169F3
