import FastSeed
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
private lemma fast_step (k m v : ℕ) : fastSeed (k+1) m v = fastSeed k (m*3) v + fastSeed k (m*3) (v+m) := rfl
theorem seedNode_8_32 : fastSeed 8 6561 9 = 10039405969823208139 := by decide +kernel
theorem seedNode_8_33 : fastSeed 8 6561 2196 = 80099692316462525 := by decide +kernel
theorem seedNode_7_16 : fastSeed 9 2187 9 = 10119505662139670664 := (fast_step 8 2187 9).trans (congrArg₂ Nat.add seedNode_8_32 seedNode_8_33)
theorem seedNode_8_34 : fastSeed 8 6561 738 = 172844656119863267 := by decide +kernel
theorem seedNode_8_35 : fastSeed 8 6561 2925 = 67575305167691032 := by decide +kernel
theorem seedNode_7_17 : fastSeed 9 2187 738 = 240419961287554299 := (fast_step 8 2187 738).trans (congrArg₂ Nat.add seedNode_8_34 seedNode_8_35)
theorem seedNode_6_8 : fastSeed 10 729 9 = 10359925623427224963 := (fast_step 9 729 9).trans (congrArg₂ Nat.add seedNode_7_16 seedNode_7_17)
theorem seedNode_8_36 : fastSeed 8 6561 252 = 433998065091106589 := by decide +kernel
theorem seedNode_8_37 : fastSeed 8 6561 2439 = 75154472884383266 := by decide +kernel
theorem seedNode_7_18 : fastSeed 9 2187 252 = 509152537975489855 := (fast_step 8 2187 252).trans (congrArg₂ Nat.add seedNode_8_36 seedNode_8_37)
theorem seedNode_8_38 : fastSeed 8 6561 981 = 138802860535125960 := by decide +kernel
theorem seedNode_8_39 : fastSeed 8 6561 3168 = 64592489867283912 := by decide +kernel
theorem seedNode_7_19 : fastSeed 9 2187 981 = 203395350402409872 := (fast_step 8 2187 981).trans (congrArg₂ Nat.add seedNode_8_38 seedNode_8_39)
theorem seedNode_6_9 : fastSeed 10 729 252 = 712547888377899727 := (fast_step 9 729 252).trans (congrArg₂ Nat.add seedNode_7_18 seedNode_7_19)
theorem seedNode_5_4 : fastSeed 11 243 9 = 11072473511805124690 := (fast_step 10 243 9).trans (congrArg₂ Nat.add seedNode_6_8 seedNode_6_9)
theorem seedNode_8_40 : fastSeed 8 6561 90 = 1138080798192475309 := by decide +kernel
theorem seedNode_8_41 : fastSeed 8 6561 2277 = 78341752376692104 := by decide +kernel
theorem seedNode_7_20 : fastSeed 9 2187 90 = 1216422550569167413 := (fast_step 8 2187 90).trans (congrArg₂ Nat.add seedNode_8_40 seedNode_8_41)
theorem seedNode_8_42 : fastSeed 8 6561 819 = 159288818241091970 := by decide +kernel
theorem seedNode_8_43 : fastSeed 8 6561 3006 = 66532306496009752 := by decide +kernel
theorem seedNode_7_21 : fastSeed 9 2187 819 = 225821124737101722 := (fast_step 8 2187 819).trans (congrArg₂ Nat.add seedNode_8_42 seedNode_8_43)
theorem seedNode_6_10 : fastSeed 10 729 90 = 1442243675306269135 := (fast_step 9 729 90).trans (congrArg₂ Nat.add seedNode_7_20 seedNode_7_21)
theorem seedNode_8_44 : fastSeed 8 6561 333 = 337929748965672369 := by decide +kernel
theorem seedNode_8_45 : fastSeed 8 6561 2520 = 73704313564043079 := by decide +kernel
theorem seedNode_7_22 : fastSeed 9 2187 333 = 411634062529715448 := (fast_step 8 2187 333).trans (congrArg₂ Nat.add seedNode_8_44 seedNode_8_45)
theorem seedNode_8_46 : fastSeed 8 6561 1062 = 130864361241300919 := by decide +kernel
theorem seedNode_8_47 : fastSeed 8 6561 3249 = 63688557407241166 := by decide +kernel
theorem seedNode_7_23 : fastSeed 9 2187 1062 = 194552918648542085 := (fast_step 8 2187 1062).trans (congrArg₂ Nat.add seedNode_8_46 seedNode_8_47)
theorem seedNode_6_11 : fastSeed 10 729 333 = 606186981178257533 := (fast_step 9 729 333).trans (congrArg₂ Nat.add seedNode_7_22 seedNode_7_23)
theorem seedNode_5_5 : fastSeed 11 243 90 = 2048430656484526668 := (fast_step 10 243 90).trans (congrArg₂ Nat.add seedNode_6_10 seedNode_6_11)
theorem seedNode_4_2 : fastSeed 12 81 9 = 13120904168289651358 := (fast_step 11 81 9).trans (congrArg₂ Nat.add seedNode_5_4 seedNode_5_5)
theorem seedNode_8_48 : fastSeed 8 6561 36 = 2742032714569580502 := by decide +kernel
theorem seedNode_8_49 : fastSeed 8 6561 2223 = 79500377033318492 := by decide +kernel
theorem seedNode_7_24 : fastSeed 9 2187 36 = 2821533091602898994 := (fast_step 8 2187 36).trans (congrArg₂ Nat.add seedNode_8_48 seedNode_8_49)
theorem seedNode_8_50 : fastSeed 8 6561 765 = 168011546103259146 := by decide +kernel
theorem seedNode_8_51 : fastSeed 8 6561 2952 = 67221838440806282 := by decide +kernel
theorem seedNode_7_25 : fastSeed 9 2187 765 = 235233384544065428 := (fast_step 8 2187 765).trans (congrArg₂ Nat.add seedNode_8_50 seedNode_8_51)
theorem seedNode_6_12 : fastSeed 10 729 36 = 3056766476146964422 := (fast_step 9 729 36).trans (congrArg₂ Nat.add seedNode_7_24 seedNode_7_25)
theorem seedNode_8_52 : fastSeed 8 6561 279 = 395812658053934992 := by decide +kernel
theorem seedNode_8_53 : fastSeed 8 6561 2466 = 74661259787896576 := by decide +kernel
theorem seedNode_7_26 : fastSeed 9 2187 279 = 470473917841831568 := (fast_step 8 2187 279).trans (congrArg₂ Nat.add seedNode_8_52 seedNode_8_53)
theorem seedNode_8_54 : fastSeed 8 6561 1008 = 136017906490823463 := by decide +kernel
theorem seedNode_8_55 : fastSeed 8 6561 3195 = 64286573584243815 := by decide +kernel
theorem seedNode_7_27 : fastSeed 9 2187 1008 = 200304480075067278 := (fast_step 8 2187 1008).trans (congrArg₂ Nat.add seedNode_8_54 seedNode_8_55)
theorem seedNode_6_13 : fastSeed 10 729 279 = 670778397916898846 := (fast_step 9 729 279).trans (congrArg₂ Nat.add seedNode_7_26 seedNode_7_27)
theorem seedNode_5_6 : fastSeed 11 243 36 = 3727544874063863268 := (fast_step 10 243 36).trans (congrArg₂ Nat.add seedNode_6_12 seedNode_6_13)
theorem seedNode_8_56 : fastSeed 8 6561 117 = 886562959319735252 := by decide +kernel
theorem seedNode_8_57 : fastSeed 8 6561 2304 = 77781518318522958 := by decide +kernel
theorem seedNode_7_28 : fastSeed 9 2187 117 = 964344477638258210 := (fast_step 8 2187 117).trans (congrArg₂ Nat.add seedNode_8_56 seedNode_8_57)
theorem seedNode_8_58 : fastSeed 8 6561 846 = 155339115990063032 := by decide +kernel
theorem seedNode_8_59 : fastSeed 8 6561 3033 = 66195938671719075 := by decide +kernel
theorem seedNode_7_29 : fastSeed 9 2187 846 = 221535054661782107 := (fast_step 8 2187 846).trans (congrArg₂ Nat.add seedNode_8_58 seedNode_8_59)
theorem seedNode_6_14 : fastSeed 10 729 117 = 1185879532300040317 := (fast_step 9 729 117).trans (congrArg₂ Nat.add seedNode_7_28 seedNode_7_29)
theorem seedNode_8_60 : fastSeed 8 6561 360 = 315466948427639368 := by decide +kernel
theorem seedNode_8_61 : fastSeed 8 6561 2547 = 73239965927687309 := by decide +kernel
theorem seedNode_7_30 : fastSeed 9 2187 360 = 388706914355326677 := (fast_step 8 2187 360).trans (congrArg₂ Nat.add seedNode_8_60 seedNode_8_61)
theorem seedNode_8_62 : fastSeed 8 6561 1089 = 128475189177794375 := by decide +kernel
theorem seedNode_8_63 : fastSeed 8 6561 3276 = 63396235845329500 := by decide +kernel
theorem seedNode_7_31 : fastSeed 9 2187 1089 = 191871425023123875 := (fast_step 8 2187 1089).trans (congrArg₂ Nat.add seedNode_8_62 seedNode_8_63)
theorem seedNode_6_15 : fastSeed 10 729 360 = 580578339378450552 := (fast_step 9 729 360).trans (congrArg₂ Nat.add seedNode_7_30 seedNode_7_31)
theorem seedNode_5_7 : fastSeed 11 243 117 = 1766457871678490869 := (fast_step 10 243 117).trans (congrArg₂ Nat.add seedNode_6_14 seedNode_6_15)
theorem seedNode_4_3 : fastSeed 12 81 36 = 5494002745742354137 := (fast_step 11 81 36).trans (congrArg₂ Nat.add seedNode_5_6 seedNode_5_7)
theorem seedNode_3_1 : fastSeed 13 27 9 = 18614906914032005495 := (fast_step 12 27 9).trans (congrArg₂ Nat.add seedNode_4_2 seedNode_4_3)
end Erdos169F3
