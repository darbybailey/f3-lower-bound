import FastSeed
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
theorem seedNode_8_192 : seedAux 8 6561 4 = 20039420095500038105 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_193 : seedAux 8 6561 2191 = 80212196672802392 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_96 : seedAux 9 2187 4 = 20119632292172840497 := (seed_step 8 2187 4).trans (congrArg₂ Nat.add seedNode_8_192 seedNode_8_193)
theorem seedNode_8_194 : seedAux 8 6561 733 = 173778228368550859 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_195 : seedAux 8 6561 2920 = 67641416818638135 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_97 : seedAux 9 2187 733 = 241419645187188994 := (seed_step 8 2187 733).trans (congrArg₂ Nat.add seedNode_8_194 seedNode_8_195)
theorem seedNode_6_48 : seedAux 10 729 4 = 20361051937360029491 := (seed_step 9 729 4).trans (congrArg₂ Nat.add seedNode_7_96 seedNode_7_97)
theorem seedNode_8_196 : seedAux 8 6561 247 = 441980220479729442 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_197 : seedAux 8 6561 2434 = 75246924467391915 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_98 : seedAux 9 2187 247 = 517227144947121357 := (seed_step 8 2187 247).trans (congrArg₂ Nat.add seedNode_8_196 seedNode_8_197)
theorem seedNode_8_198 : seedAux 8 6561 976 = 139335160834274208 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_199 : seedAux 8 6561 3163 = 64649659802424138 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_99 : seedAux 9 2187 976 = 203984820636698346 := (seed_step 8 2187 976).trans (congrArg₂ Nat.add seedNode_8_198 seedNode_8_199)
theorem seedNode_6_49 : seedAux 10 729 247 = 721211965583819703 := (seed_step 9 729 247).trans (congrArg₂ Nat.add seedNode_7_98 seedNode_7_99)
theorem seedNode_5_24 : seedAux 11 243 4 = 21082263902943849194 := (seed_step 10 243 4).trans (congrArg₂ Nat.add seedNode_6_48 seedNode_6_49)
theorem seedNode_8_200 : seedAux 8 6561 85 = 1201984225977263307 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_201 : seedAux 8 6561 2272 = 78446865512745725 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_100 : seedAux 9 2187 85 = 1280431091490009032 := (seed_step 8 2187 85).trans (congrArg₂ Nat.add seedNode_8_200 seedNode_8_201)
theorem seedNode_8_202 : seedAux 8 6561 814 = 160048553166329477 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_203 : seedAux 8 6561 3001 = 66595201447030684 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_101 : seedAux 9 2187 814 = 226643754613360161 := (seed_step 8 2187 814).trans (congrArg₂ Nat.add seedNode_8_202 seedNode_8_203)
theorem seedNode_6_50 : seedAux 10 729 85 = 1507074846103369193 := (seed_step 9 729 85).trans (congrArg₂ Nat.add seedNode_7_100 seedNode_7_101)
theorem seedNode_8_204 : seedAux 8 6561 328 = 342492917732392092 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_205 : seedAux 8 6561 2515 = 73791317497130632 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_102 : seedAux 9 2187 328 = 416284235229522724 := (seed_step 8 2187 328).trans (congrArg₂ Nat.add seedNode_8_204 seedNode_8_205)
theorem seedNode_8_206 : seedAux 8 6561 1057 = 131319891211900331 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_207 : seedAux 8 6561 3244 = 63743173026417641 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_103 : seedAux 9 2187 1057 = 195063064238317972 := (seed_step 8 2187 1057).trans (congrArg₂ Nat.add seedNode_8_206 seedNode_8_207)
theorem seedNode_6_51 : seedAux 10 729 328 = 611347299467840696 := (seed_step 9 729 328).trans (congrArg₂ Nat.add seedNode_7_102 seedNode_7_103)
theorem seedNode_5_25 : seedAux 11 243 85 = 2118422145571209889 := (seed_step 10 243 85).trans (congrArg₂ Nat.add seedNode_6_50 seedNode_6_51)
theorem seedNode_4_12 : seedAux 12 81 4 = 23200686048515059083 := (seed_step 11 81 4).trans (congrArg₂ Nat.add seedNode_5_24 seedNode_5_25)
theorem seedNode_8_208 : seedAux 8 6561 31 = 3164344037486304400 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_209 : seedAux 8 6561 2218 = 79610328862995958 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_104 : seedAux 9 2187 31 = 3243954366349300358 := (seed_step 8 2187 31).trans (congrArg₂ Nat.add seedNode_8_208 seedNode_8_209)
theorem seedNode_8_210 : seedAux 8 6561 760 = 168881001464859591 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_211 : seedAux 8 6561 2947 = 67286849062732806 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_105 : seedAux 9 2187 760 = 236167850527592397 := (seed_step 8 2187 760).trans (congrArg₂ Nat.add seedNode_8_210 seedNode_8_211)
theorem seedNode_6_52 : seedAux 10 729 31 = 3480122216876892755 := (seed_step 9 729 31).trans (congrArg₂ Nat.add seedNode_7_104 seedNode_7_105)
theorem seedNode_8_212 : seedAux 8 6561 274 = 402319340352873437 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_213 : seedAux 8 6561 2461 = 74751836694181780 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_106 : seedAux 9 2187 274 = 477071177047055217 := (seed_step 8 2187 274).trans (congrArg₂ Nat.add seedNode_8_212 seedNode_8_213)
theorem seedNode_8_214 : seedAux 8 6561 1003 = 136522553847848853 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_215 : seedAux 8 6561 3190 = 64342871031252668 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_107 : seedAux 9 2187 1003 = 200865424879101521 := (seed_step 8 2187 1003).trans (congrArg₂ Nat.add seedNode_8_214 seedNode_8_215)
theorem seedNode_6_53 : seedAux 10 729 274 = 677936601926156738 := (seed_step 9 729 274).trans (congrArg₂ Nat.add seedNode_7_106 seedNode_7_107)
theorem seedNode_5_26 : seedAux 11 243 31 = 4158058818803049493 := (seed_step 10 243 31).trans (congrArg₂ Nat.add seedNode_6_52 seedNode_6_53)
theorem seedNode_8_216 : seedAux 8 6561 112 = 924074816837108473 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_217 : seedAux 8 6561 2299 = 77884337050283747 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_108 : seedAux 9 2187 112 = 1001959153887392220 := (seed_step 8 2187 112).trans (congrArg₂ Nat.add seedNode_8_216 seedNode_8_217)
theorem seedNode_8_218 : seedAux 8 6561 841 = 156051703429698759 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_219 : seedAux 8 6561 3028 = 66257816954947621 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_109 : seedAux 9 2187 841 = 222309520384646380 := (seed_step 8 2187 841).trans (congrArg₂ Nat.add seedNode_8_218 seedNode_8_219)
theorem seedNode_6_54 : seedAux 10 729 112 = 1224268674272038600 := (seed_step 9 729 112).trans (congrArg₂ Nat.add seedNode_7_108 seedNode_7_109)
theorem seedNode_8_220 : seedAux 8 6561 355 = 319370426054571153 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_221 : seedAux 8 6561 2542 = 73325266631681125 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_110 : seedAux 9 2187 355 = 392695692686252278 := (seed_step 8 2187 355).trans (congrArg₂ Nat.add seedNode_8_220 seedNode_8_221)
theorem seedNode_8_222 : seedAux 8 6561 1084 = 128908851978613840 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_223 : seedAux 8 6561 3271 = 63450040755111574 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_111 : seedAux 9 2187 1084 = 192358892733725414 := (seed_step 8 2187 1084).trans (congrArg₂ Nat.add seedNode_8_222 seedNode_8_223)
theorem seedNode_6_55 : seedAux 10 729 355 = 585054585419977692 := (seed_step 9 729 355).trans (congrArg₂ Nat.add seedNode_7_110 seedNode_7_111)
theorem seedNode_5_27 : seedAux 11 243 112 = 1809323259692016292 := (seed_step 10 243 112).trans (congrArg₂ Nat.add seedNode_6_54 seedNode_6_55)
theorem seedNode_4_13 : seedAux 12 81 31 = 5967382078495065785 := (seed_step 11 81 31).trans (congrArg₂ Nat.add seedNode_5_26 seedNode_5_27)
theorem seedNode_3_6 : seedAux 13 27 4 = 29168068127010124868 := (seed_step 12 27 4).trans (congrArg₂ Nat.add seedNode_4_12 seedNode_4_13)
end Erdos169F3
