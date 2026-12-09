import TableDefs
import TableDP0
import TableDP1
import TableDP2
import TableDP3
import TableDP4
import TableDP5
import TableDP6
import TableDP7
namespace Erdos169F3
set_option maxHeartbeats 0
set_option maxRecDepth 200000
theorem all_dp_bool : witness16.all WindowSpec.checkDP = true := by
  simp only [witness16, List.all_cons, List.all_nil, dp_winZ0, dp_winS0a, dp_winS0b, dp_winS0c, dp_winS1, dp_winS2, dp_winS3, dp_winS4, dp_winS5, dp_winS6, dp_winS7, dp_winS8, dp_winS9, dp_winS10, dp_winS11, dp_winS12, dp_winS13, dp_winS14, dp_winS15, dp_winS16, dp_winS17, dp_winS18, dp_winS19, dp_winS20, dp_winS21, dp_winS22, dp_winS23, dp_winS24, dp_winS25, dp_winS26, dp_winS27, dp_winS28, dp_winS29, dp_winS30, dp_winS31, dp_winS32, dp_winS33, dp_winS34, dp_winS35, dp_winS36, dp_winS37, dp_winS38, dp_winS39, dp_winS40, dp_winS41, dp_winS42, dp_winS43, dp_winS44, dp_winS45, dp_winS46, dp_winS47, dp_winS48, dp_winS49, dp_winS50, dp_winS51, dp_winS52, dp_winS53a, dp_winS53b, dp_winS53c, dp_winS54, dp_winS55, dp_winS56, dp_winS57, dp_winS58, dp_winS59, dp_winS60, dp_winS61, dp_winS62a, dp_winS62b, dp_winS62c, dp_winS63, dp_winS64, dp_winS65, dp_winS66, dp_winS67, dp_winS68, dp_winS69a, dp_winS69b, dp_winS70, dp_winS71, dp_winS72a, dp_winS72b, dp_winS73, dp_winS74, dp_winS75, dp_winS76, dp_winS77, dp_winS78a, dp_winS78b, dp_winS78c, dp_winS79, dp_winS80, dp_winS81a, dp_winS81b, dp_winS82, dp_winS83, dp_winS84, dp_winS85, dp_winS86, dp_winS87, dp_winS88a, dp_winS88b, dp_winS89, dp_winS90a, dp_winS90b, dp_winS90c, dp_winS91, dp_winS92, dp_winS93, dp_winS94, dp_winS95, dp_winS96a, dp_winS96b, dp_winS96c, dp_winS97, dp_winS98, dp_winS99a, dp_winS99b, dp_winS100, dp_winS101, dp_winS102, dp_winS103, dp_winS104, dp_winS105a, dp_winS105b, dp_winS105c, dp_winS106, dp_winS107a, dp_winS107b, dp_winS107c, dp_winS108, dp_winS109, dp_winS110, dp_winS111, dp_winS112, Bool.and_self]
theorem all_dp_ok : ∀ i < witness16.length, (witness16.getD i defaultWin).checkDP = true := by
  intro i hi
  apply List.all_eq_true.mp all_dp_bool
  simpa [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem hi] using List.getElem_mem hi
theorem witness16_strict : checkStrict witness16 = true := by decide +kernel
theorem witness16_condW : checkCondW witness16 = true := by decide +kernel
def witness_geometry :=
  @assembled_ap_free witness16 all_dp_ok witness16_strict witness16_condW
#print axioms witness_geometry
end Erdos169F3
