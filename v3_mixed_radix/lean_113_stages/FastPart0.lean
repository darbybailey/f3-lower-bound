import FastSeed
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
private lemma fast_step (k m v : ℕ) : fastSeed (k+1) m v = fastSeed k (m*3) v + fastSeed k (m*3) (v+m) := rfl
theorem seedNode_8_0 : fastSeed 8 6561 0 = 100039431409474477889 := by decide +kernel
theorem seedNode_8_1 : fastSeed 8 6561 2187 = 80302547721045847 := by decide +kernel
theorem seedNode_7_0 : fastSeed 9 2187 0 = 100119733957195523736 := (fast_step 8 2187 0).trans (congrArg₂ Nat.add seedNode_8_0 seedNode_8_1)
theorem seedNode_8_2 : fastSeed 8 6561 729 = 174534187666301745 := by decide +kernel
theorem seedNode_8_3 : fastSeed 8 6561 2916 = 67694455257594863 := by decide +kernel
theorem seedNode_7_1 : fastSeed 9 2187 729 = 242228642923896608 := (fast_step 8 2187 729).trans (congrArg₂ Nat.add seedNode_8_2 seedNode_8_3)
theorem seedNode_6_0 : fastSeed 10 729 0 = 100361962600119420344 := (fast_step 9 729 0).trans (congrArg₂ Nat.add seedNode_7_0 seedNode_7_1)
theorem seedNode_8_4 : fastSeed 8 6561 243 = 448601104445047501 := by decide +kernel
theorem seedNode_8_5 : fastSeed 8 6561 2430 = 75321140451915086 := by decide +kernel
theorem seedNode_7_2 : fastSeed 9 2187 243 = 523922244896962587 := (fast_step 8 2187 243).trans (congrArg₂ Nat.add seedNode_8_4 seedNode_8_5)
theorem seedNode_8_6 : fastSeed 8 6561 972 = 139764866522546770 := by decide +kernel
theorem seedNode_8_7 : fastSeed 8 6561 3159 = 64695513769088241 := by decide +kernel
theorem seedNode_7_3 : fastSeed 9 2187 972 = 204460380291635011 := (fast_step 8 2187 972).trans (congrArg₂ Nat.add seedNode_8_6 seedNode_8_7)
theorem seedNode_6_1 : fastSeed 10 729 243 = 728382625188597598 := (fast_step 9 729 243).trans (congrArg₂ Nat.add seedNode_7_2 seedNode_7_3)
theorem seedNode_5_0 : fastSeed 11 243 0 = 101090345225308017942 := (fast_step 10 243 0).trans (congrArg₂ Nat.add seedNode_6_0 seedNode_6_1)
theorem seedNode_8_8 : fastSeed 8 6561 81 = 1258716799599991296 := by decide +kernel
theorem seedNode_8_9 : fastSeed 8 6561 2268 = 78531268199128698 := by decide +kernel
theorem seedNode_7_4 : fastSeed 9 2187 81 = 1337248067799119994 := (fast_step 8 2187 81).trans (congrArg₂ Nat.add seedNode_8_8 seedNode_8_9)
theorem seedNode_8_10 : fastSeed 8 6561 810 = 160662992894117683 := by decide +kernel
theorem seedNode_8_11 : fastSeed 8 6561 2997 = 66645655040331477 := by decide +kernel
theorem seedNode_7_5 : fastSeed 9 2187 810 = 227308647934449160 := (fast_step 8 2187 810).trans (congrArg₂ Nat.add seedNode_8_10 seedNode_8_11)
theorem seedNode_6_2 : fastSeed 10 729 81 = 1564556715733569154 := (fast_step 9 729 81).trans (congrArg₂ Nat.add seedNode_7_4 seedNode_7_5)
theorem seedNode_8_12 : fastSeed 8 6561 324 = 346244268207709550 := by decide +kernel
theorem seedNode_8_13 : fastSeed 8 6561 2511 = 73861151922419735 := by decide +kernel
theorem seedNode_7_6 : fastSeed 9 2187 324 = 420105420130129285 := (fast_step 8 2187 324).trans (congrArg₂ Nat.add seedNode_8_12 seedNode_8_13)
theorem seedNode_8_14 : fastSeed 8 6561 1053 = 131687360939197982 := by decide +kernel
theorem seedNode_8_15 : fastSeed 8 6561 3240 = 63786975142670878 := by decide +kernel
theorem seedNode_7_7 : fastSeed 9 2187 1053 = 195474336081868860 := (fast_step 8 2187 1053).trans (congrArg₂ Nat.add seedNode_8_14 seedNode_8_15)
theorem seedNode_6_3 : fastSeed 10 729 324 = 615579756211998145 := (fast_step 9 729 324).trans (congrArg₂ Nat.add seedNode_7_6 seedNode_7_7)
theorem seedNode_5_1 : fastSeed 11 243 81 = 2180136471945567299 := (fast_step 10 243 81).trans (congrArg₂ Nat.add seedNode_6_2 seedNode_6_3)
theorem seedNode_4_0 : fastSeed 12 81 0 = 103270481697253585241 := (fast_step 11 81 0).trans (congrArg₂ Nat.add seedNode_5_0 seedNode_5_1)
theorem seedNode_8_16 : fastSeed 8 6561 27 = 3610783842685217545 := by decide +kernel
theorem seedNode_8_17 : fastSeed 8 6561 2214 = 79698625520390436 := by decide +kernel
theorem seedNode_7_8 : fastSeed 9 2187 27 = 3690482468205607981 := (fast_step 8 2187 27).trans (congrArg₂ Nat.add seedNode_8_16 seedNode_8_17)
theorem seedNode_8_18 : fastSeed 8 6561 756 = 169584733751470410 := by decide +kernel
theorem seedNode_8_19 : fastSeed 8 6561 2943 = 67339002710200537 := by decide +kernel
theorem seedNode_7_9 : fastSeed 9 2187 756 = 236923736461670947 := (fast_step 8 2187 756).trans (congrArg₂ Nat.add seedNode_8_18 seedNode_8_19)
theorem seedNode_6_4 : fastSeed 10 729 27 = 3927406204667278928 := (fast_step 9 729 27).trans (congrArg₂ Nat.add seedNode_7_8 seedNode_7_9)
theorem seedNode_8_20 : fastSeed 8 6561 270 = 407697219357417810 := by decide +kernel
theorem seedNode_8_21 : fastSeed 8 6561 2457 = 74824544781827041 := by decide +kernel
theorem seedNode_7_10 : fastSeed 9 2187 270 = 482521764139244851 := (fast_step 8 2187 270).trans (congrArg₂ Nat.add seedNode_8_20 seedNode_8_21)
theorem seedNode_8_22 : fastSeed 8 6561 999 = 136929834351262362 := by decide +kernel
theorem seedNode_8_23 : fastSeed 8 6561 3186 = 64388024113990249 := by decide +kernel
theorem seedNode_7_11 : fastSeed 9 2187 999 = 201317858465252611 := (fast_step 8 2187 999).trans (congrArg₂ Nat.add seedNode_8_22 seedNode_8_23)
theorem seedNode_6_5 : fastSeed 10 729 270 = 683839622604497462 := (fast_step 9 729 270).trans (congrArg₂ Nat.add seedNode_7_10 seedNode_7_11)
theorem seedNode_5_2 : fastSeed 11 243 27 = 4611245827271776390 := (fast_step 10 243 27).trans (congrArg₂ Nat.add seedNode_6_4 seedNode_6_5)
theorem seedNode_8_24 : fastSeed 8 6561 108 = 956561256039487137 := by decide +kernel
theorem seedNode_8_25 : fastSeed 8 6561 2295 = 77966893500338829 := by decide +kernel
theorem seedNode_7_12 : fastSeed 9 2187 108 = 1034528149539825966 := (fast_step 8 2187 108).trans (congrArg₂ Nat.add seedNode_8_24 seedNode_8_25)
theorem seedNode_8_26 : fastSeed 8 6561 837 = 156627806591032605 := by decide +kernel
theorem seedNode_8_27 : fastSeed 8 6561 3024 = 66307453652566126 := by decide +kernel
theorem seedNode_7_13 : fastSeed 9 2187 837 = 222935260243598731 := (fast_step 8 2187 837).trans (congrArg₂ Nat.add seedNode_8_26 seedNode_8_27)
theorem seedNode_6_6 : fastSeed 10 729 108 = 1257463409783424697 := (fast_step 9 729 108).trans (congrArg₂ Nat.add seedNode_7_12 seedNode_7_13)
theorem seedNode_8_28 : fastSeed 8 6561 351 = 322572799479452036 := by decide +kernel
theorem seedNode_8_29 : fastSeed 8 6561 2538 = 73393731309602606 := by decide +kernel
theorem seedNode_7_14 : fastSeed 9 2187 351 = 395966530789054642 := (fast_step 8 2187 351).trans (congrArg₂ Nat.add seedNode_8_28 seedNode_8_29)
theorem seedNode_8_30 : fastSeed 8 6561 1080 = 129258606816532105 := by decide +kernel
theorem seedNode_8_31 : fastSeed 8 6561 3267 = 63493191685384562 := by decide +kernel
theorem seedNode_7_15 : fastSeed 9 2187 1080 = 192751798501916667 := (fast_step 8 2187 1080).trans (congrArg₂ Nat.add seedNode_8_30 seedNode_8_31)
theorem seedNode_6_7 : fastSeed 10 729 351 = 588718329290971309 := (fast_step 9 729 351).trans (congrArg₂ Nat.add seedNode_7_14 seedNode_7_15)
theorem seedNode_5_3 : fastSeed 11 243 108 = 1846181739074396006 := (fast_step 10 243 108).trans (congrArg₂ Nat.add seedNode_6_6 seedNode_6_7)
theorem seedNode_4_1 : fastSeed 12 81 27 = 6457427566346172396 := (fast_step 11 81 27).trans (congrArg₂ Nat.add seedNode_5_2 seedNode_5_3)
theorem seedNode_3_0 : fastSeed 13 27 0 = 109727909263599757637 := (fast_step 12 27 0).trans (congrArg₂ Nat.add seedNode_4_0 seedNode_4_1)
end Erdos169F3
