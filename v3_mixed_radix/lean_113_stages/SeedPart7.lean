import FastSeed
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
theorem seedNode_8_224 : seedAux 8 6561 13 = 7182251825546303366 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_225 : seedAux 8 6561 2200 = 80010034368376551 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_112 : seedAux 9 2187 13 = 7262261859914679917 := (seed_step 8 2187 13).trans (congrArg₂ Nat.add seedNode_8_224 seedNode_8_225)
theorem seedNode_8_226 : seedAux 8 6561 742 = 172106740730867904 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_227 : seedAux 8 6561 2929 = 67522564318425494 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_113 : seedAux 9 2187 742 = 239629305049293398 := (seed_step 8 2187 742).trans (congrArg₂ Nat.add seedNode_8_226 seedNode_8_227)
theorem seedNode_6_56 : seedAux 10 729 13 = 7501891164963973315 := (seed_step 9 729 13).trans (congrArg₂ Nat.add seedNode_7_112 seedNode_7_113)
theorem seedNode_8_228 : seedAux 8 6561 256 = 427835605788945844 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_229 : seedAux 8 6561 2443 = 75080765002904370 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_114 : seedAux 9 2187 256 = 502916370791850214 := (seed_step 8 2187 256).trans (congrArg₂ Nat.add seedNode_8_228 seedNode_8_229)
theorem seedNode_8_230 : seedAux 8 6561 985 = 138380834884725183 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_231 : seedAux 8 6561 3172 = 64546871466744303 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_115 : seedAux 9 2187 985 = 202927706351469486 := (seed_step 8 2187 985).trans (congrArg₂ Nat.add seedNode_8_230 seedNode_8_231)
theorem seedNode_6_57 : seedAux 10 729 256 = 705844077143319700 := (seed_step 9 729 256).trans (congrArg₂ Nat.add seedNode_7_114 seedNode_7_115)
theorem seedNode_5_28 : seedAux 11 243 13 = 8207735242107293015 := (seed_step 10 243 13).trans (congrArg₂ Nat.add seedNode_6_56 seedNode_6_57)
theorem seedNode_8_232 : seedAux 8 6561 94 = 1091800227971240602 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_233 : seedAux 8 6561 2281 = 78257972291842549 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_116 : seedAux 9 2187 94 = 1170058200263083151 := (seed_step 8 2187 94).trans (congrArg₂ Nat.add seedNode_8_232 seedNode_8_233)
theorem seedNode_8_234 : seedAux 8 6561 823 = 158687577280785039 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_235 : seedAux 8 6561 3010 = 66482127587511993 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_117 : seedAux 9 2187 823 = 225169704868297032 := (seed_step 8 2187 823).trans (congrArg₂ Nat.add seedNode_8_234 seedNode_8_235)
theorem seedNode_6_58 : seedAux 10 729 94 = 1395227905131380183 := (seed_step 9 729 94).trans (congrArg₂ Nat.add seedNode_7_116 seedNode_7_117)
theorem seedNode_8_236 : seedAux 8 6561 337 = 334376152325028379 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_237 : seedAux 8 6561 2524 = 73634940525964902 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_118 : seedAux 9 2187 337 = 408011092850993281 := (seed_step 8 2187 337).trans (congrArg₂ Nat.add seedNode_8_236 seedNode_8_237)
theorem seedNode_8_238 : seedAux 8 6561 1066 = 130502945999706018 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_239 : seedAux 8 6561 3253 = 63644974106741152 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_119 : seedAux 9 2187 1066 = 194147920106447170 := (seed_step 8 2187 1066).trans (congrArg₂ Nat.add seedNode_8_238 seedNode_8_239)
theorem seedNode_6_59 : seedAux 10 729 337 = 602159012957440451 := (seed_step 9 729 337).trans (congrArg₂ Nat.add seedNode_7_118 seedNode_7_119)
theorem seedNode_5_29 : seedAux 11 243 94 = 1997386918088820634 := (seed_step 10 243 94).trans (congrArg₂ Nat.add seedNode_6_58 seedNode_6_59)
theorem seedNode_4_14 : seedAux 12 81 13 = 10205122160196113649 := (seed_step 11 81 13).trans (congrArg₂ Nat.add seedNode_5_28 seedNode_5_29)
theorem seedNode_8_240 : seedAux 8 6561 40 = 2478343194864891206 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_241 : seedAux 8 6561 2227 = 79412748833472266 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_120 : seedAux 9 2187 40 = 2557755943698363472 := (seed_step 8 2187 40).trans (congrArg₂ Nat.add seedNode_8_240 seedNode_8_241)
theorem seedNode_8_242 : seedAux 8 6561 769 = 167324012059206248 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_243 : seedAux 8 6561 2956 = 67169974469682459 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_121 : seedAux 9 2187 769 = 234493986528888707 := (seed_step 8 2187 769).trans (congrArg₂ Nat.add seedNode_8_242 seedNode_8_243)
theorem seedNode_6_60 : seedAux 10 729 40 = 2792249930227252179 := (seed_step 9 729 40).trans (congrArg₂ Nat.add seedNode_7_120 seedNode_7_121)
theorem seedNode_8_244 : seedAux 8 6561 283 = 390771948260934998 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_245 : seedAux 8 6561 2470 = 74589043549534568 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_122 : seedAux 9 2187 283 = 465360991810469566 := (seed_step 8 2187 283).trans (congrArg₂ Nat.add seedNode_8_244 seedNode_8_245)
theorem seedNode_8_246 : seedAux 8 6561 1012 = 135617705603475297 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_247 : seedAux 8 6561 3199 = 64241650296391010 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_123 : seedAux 9 2187 1012 = 199859355899866307 := (seed_step 8 2187 1012).trans (congrArg₂ Nat.add seedNode_8_246 seedNode_8_247)
theorem seedNode_6_61 : seedAux 10 729 283 = 665220347710335873 := (seed_step 9 729 283).trans (congrArg₂ Nat.add seedNode_7_122 seedNode_7_123)
theorem seedNode_5_30 : seedAux 11 243 40 = 3457470277937588052 := (seed_step 10 243 40).trans (congrArg₂ Nat.add seedNode_6_60 seedNode_6_61)
theorem seedNode_8_248 : seedAux 8 6561 121 = 858766490201081696 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_249 : seedAux 8 6561 2308 = 77699563124757717 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_124 : seedAux 9 2187 121 = 936466053325839413 := (seed_step 8 2187 121).trans (congrArg₂ Nat.add seedNode_8_248 seedNode_8_249)
theorem seedNode_8_250 : seedAux 8 6561 850 = 154774987213216414 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_251 : seedAux 8 6561 3037 = 66146569556259861 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_125 : seedAux 9 2187 850 = 220921556769476275 := (seed_step 8 2187 850).trans (congrArg₂ Nat.add seedNode_8_250 seedNode_8_251)
theorem seedNode_6_62 : seedAux 10 729 121 = 1157387610095315688 := (seed_step 9 729 121).trans (congrArg₂ Nat.add seedNode_7_124 seedNode_7_125)
theorem seedNode_8_252 : seedAux 8 6561 364 = 312420923280925361 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_253 : seedAux 8 6561 2551 = 73171948357449534 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_126 : seedAux 9 2187 364 = 385592871638374895 := (seed_step 8 2187 364).trans (congrArg₂ Nat.add seedNode_8_252 seedNode_8_253)
theorem seedNode_8_254 : seedAux 8 6561 1093 = 128131050058790498 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_255 : seedAux 8 6561 3280 = 63353298507644038 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_127 : seedAux 9 2187 1093 = 191484348566434536 := (seed_step 8 2187 1093).trans (congrArg₂ Nat.add seedNode_8_254 seedNode_8_255)
theorem seedNode_6_63 : seedAux 10 729 364 = 577077220204809431 := (seed_step 9 729 364).trans (congrArg₂ Nat.add seedNode_7_126 seedNode_7_127)
theorem seedNode_5_31 : seedAux 11 243 121 = 1734464830300125119 := (seed_step 10 243 121).trans (congrArg₂ Nat.add seedNode_6_62 seedNode_6_63)
theorem seedNode_4_15 : seedAux 12 81 40 = 5191935108237713171 := (seed_step 11 81 40).trans (congrArg₂ Nat.add seedNode_5_30 seedNode_5_31)
theorem seedNode_3_7 : seedAux 13 27 13 = 15397057268433826820 := (seed_step 12 27 13).trans (congrArg₂ Nat.add seedNode_4_14 seedNode_4_15)
end Erdos169F3
