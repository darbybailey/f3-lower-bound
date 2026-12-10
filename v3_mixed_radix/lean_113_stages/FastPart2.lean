import FastSeed
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
private lemma fast_step (k m v : ℕ) : fastSeed (k+1) m v = fastSeed k (m*3) v + fastSeed k (m*3) (v+m) := rfl
theorem seedNode_8_64 : fastSeed 8 6561 3 = 25039422922873248857 := by decide +kernel
theorem seedNode_8_65 : fastSeed 8 6561 2190 = 80234755392980830 := by decide +kernel
theorem seedNode_7_32 : fastSeed 9 2187 3 = 25119657678266229687 := (fast_step 8 2187 3).trans (congrArg₂ Nat.add seedNode_8_64 seedNode_8_65)
theorem seedNode_8_66 : fastSeed 8 6561 732 = 173966453532485225 := by decide +kernel
theorem seedNode_8_67 : fastSeed 8 6561 2919 = 67654663976902770 := by decide +kernel
theorem seedNode_7_33 : fastSeed 9 2187 732 = 241621117509387995 := (fast_step 8 2187 732).trans (congrArg₂ Nat.add seedNode_8_66 seedNode_8_67)
theorem seedNode_6_16 : fastSeed 10 729 3 = 25361278795775617682 := (fast_step 9 729 3).trans (congrArg₂ Nat.add seedNode_7_32 seedNode_7_33)
theorem seedNode_8_68 : fastSeed 8 6561 246 = 443615368825136009 := by decide +kernel
theorem seedNode_8_69 : fastSeed 8 6561 2433 = 75265457185526745 := by decide +kernel
theorem seedNode_7_34 : fastSeed 9 2187 246 = 518880826010662754 := (fast_step 8 2187 246).trans (congrArg₂ Nat.add seedNode_8_68 seedNode_8_69)
theorem seedNode_8_70 : fastSeed 8 6561 975 = 139442263159403474 := by decide +kernel
theorem seedNode_8_71 : fastSeed 8 6561 3162 = 64661113441039440 := by decide +kernel
theorem seedNode_7_35 : fastSeed 9 2187 975 = 204103376600442914 := (fast_step 8 2187 975).trans (congrArg₂ Nat.add seedNode_8_70 seedNode_8_71)
theorem seedNode_6_17 : fastSeed 10 729 246 = 722984202611105668 := (fast_step 9 729 246).trans (congrArg₂ Nat.add seedNode_7_34 seedNode_7_35)
theorem seedNode_5_8 : fastSeed 11 243 3 = 26084262998386723350 := (fast_step 10 243 3).trans (congrArg₂ Nat.add seedNode_6_16 seedNode_6_17)
theorem seedNode_8_72 : fastSeed 8 6561 84 = 1215666884500497983 := by decide +kernel
theorem seedNode_8_73 : fastSeed 8 6561 2271 = 78467940101806522 := by decide +kernel
theorem seedNode_7_36 : fastSeed 9 2187 84 = 1294134824602304505 := (fast_step 8 2187 84).trans (congrArg₂ Nat.add seedNode_8_72 seedNode_8_73)
theorem seedNode_8_74 : fastSeed 8 6561 813 = 160201604702062491 := by decide +kernel
theorem seedNode_8_75 : fastSeed 8 6561 3000 = 66607803353594324 := by decide +kernel
theorem seedNode_7_37 : fastSeed 9 2187 813 = 226809408055656815 := (fast_step 8 2187 813).trans (congrArg₂ Nat.add seedNode_8_74 seedNode_8_75)
theorem seedNode_6_18 : fastSeed 10 729 84 = 1520944232657961320 := (fast_step 9 729 84).trans (congrArg₂ Nat.add seedNode_7_36 seedNode_7_37)
theorem seedNode_8_76 : fastSeed 8 6561 327 = 343422200397628805 := by decide +kernel
theorem seedNode_8_77 : fastSeed 8 6561 2514 = 73808756785023366 := by decide +kernel
theorem seedNode_7_38 : fastSeed 9 2187 327 = 417230957182652171 := (fast_step 8 2187 327).trans (congrArg₂ Nat.add seedNode_8_76 seedNode_8_77)
theorem seedNode_8_78 : fastSeed 8 6561 1056 = 131411503394002127 := by decide +kernel
theorem seedNode_8_79 : fastSeed 8 6561 3243 = 63754114403967515 := by decide +kernel
theorem seedNode_7_39 : fastSeed 9 2187 1056 = 195165617797969642 := (fast_step 8 2187 1056).trans (congrArg₂ Nat.add seedNode_8_78 seedNode_8_79)
theorem seedNode_6_19 : fastSeed 10 729 327 = 612396574980621813 := (fast_step 9 729 327).trans (congrArg₂ Nat.add seedNode_7_38 seedNode_7_39)
theorem seedNode_5_9 : fastSeed 11 243 84 = 2133340807638583133 := (fast_step 10 243 84).trans (congrArg₂ Nat.add seedNode_6_18 seedNode_6_19)
theorem seedNode_4_4 : fastSeed 12 81 3 = 28217603806025306483 := (fast_step 11 81 3).trans (congrArg₂ Nat.add seedNode_5_8 seedNode_5_9)
theorem seedNode_8_80 : fastSeed 8 6561 30 = 3265153296434590997 := by decide +kernel
theorem seedNode_8_81 : fastSeed 8 6561 2217 = 79632375019985217 := by decide +kernel
theorem seedNode_7_40 : fastSeed 9 2187 30 = 3344785671454576214 := (fast_step 8 2187 30).trans (congrArg₂ Nat.add seedNode_8_80 seedNode_8_81)
theorem seedNode_8_82 : fastSeed 8 6561 759 = 169056248502205228 := by decide +kernel
theorem seedNode_8_83 : fastSeed 8 6561 2946 = 67299875354710575 := by decide +kernel
theorem seedNode_7_41 : fastSeed 9 2187 759 = 236356123856915803 := (fast_step 8 2187 759).trans (congrArg₂ Nat.add seedNode_8_82 seedNode_8_83)
theorem seedNode_6_20 : fastSeed 10 729 30 = 3581141795311492017 := (fast_step 9 729 30).trans (congrArg₂ Nat.add seedNode_7_40 seedNode_7_41)
theorem seedNode_8_84 : fastSeed 8 6561 273 = 403649117519668661 := by decide +kernel
theorem seedNode_8_85 : fastSeed 8 6561 2460 = 74769993119934730 := by decide +kernel
theorem seedNode_7_42 : fastSeed 9 2187 273 = 478419110639603391 := (fast_step 8 2187 273).trans (congrArg₂ Nat.add seedNode_8_84 seedNode_8_85)
theorem seedNode_8_86 : fastSeed 8 6561 1002 = 136624075316800544 := by decide +kernel
theorem seedNode_8_87 : fastSeed 8 6561 3189 = 64354149690607265 := by decide +kernel
theorem seedNode_7_43 : fastSeed 9 2187 1002 = 200978225007407809 := (fast_step 8 2187 1002).trans (congrArg₂ Nat.add seedNode_8_86 seedNode_8_87)
theorem seedNode_6_21 : fastSeed 10 729 273 = 679397335647011200 := (fast_step 9 729 273).trans (congrArg₂ Nat.add seedNode_7_42 seedNode_7_43)
theorem seedNode_5_10 : fastSeed 11 243 30 = 4260539130958503217 := (fast_step 10 243 30).trans (congrArg₂ Nat.add seedNode_6_20 seedNode_6_21)
theorem seedNode_8_88 : fastSeed 8 6561 111 = 931978956101550379 := by decide +kernel
theorem seedNode_8_89 : fastSeed 8 6561 2298 = 77904950976118464 := by decide +kernel
theorem seedNode_7_44 : fastSeed 9 2187 111 = 1009883907077668843 := (fast_step 8 2187 111).trans (congrArg₂ Nat.add seedNode_8_88 seedNode_8_89)
theorem seedNode_8_90 : fastSeed 8 6561 840 = 156195222870680986 := by decide +kernel
theorem seedNode_8_91 : fastSeed 8 6561 3027 = 66270214935160246 := by decide +kernel
theorem seedNode_7_45 : fastSeed 9 2187 840 = 222465437805841232 := (fast_step 8 2187 840).trans (congrArg₂ Nat.add seedNode_8_90 seedNode_8_91)
theorem seedNode_6_22 : fastSeed 10 729 111 = 1232349344883510075 := (fast_step 9 729 111).trans (congrArg₂ Nat.add seedNode_7_44 seedNode_7_45)
theorem seedNode_8_92 : fastSeed 8 6561 354 = 320164274715539803 := by decide +kernel
theorem seedNode_8_93 : fastSeed 8 6561 2541 = 73342364081620392 := by decide +kernel
theorem seedNode_7_46 : fastSeed 9 2187 354 = 393506638797160195 := (fast_step 8 2187 354).trans (congrArg₂ Nat.add seedNode_8_92 seedNode_8_93)
theorem seedNode_8_94 : fastSeed 8 6561 1083 = 128996054005591439 := by decide +kernel
theorem seedNode_8_95 : fastSeed 8 6561 3270 = 63460819554903176 := by decide +kernel
theorem seedNode_7_47 : fastSeed 9 2187 1083 = 192456873560494615 := (fast_step 8 2187 1083).trans (congrArg₂ Nat.add seedNode_8_94 seedNode_8_95)
theorem seedNode_6_23 : fastSeed 10 729 354 = 585963512357654810 := (fast_step 9 729 354).trans (congrArg₂ Nat.add seedNode_7_46 seedNode_7_47)
theorem seedNode_5_11 : fastSeed 11 243 111 = 1818312857241164885 := (fast_step 10 243 111).trans (congrArg₂ Nat.add seedNode_6_22 seedNode_6_23)
theorem seedNode_4_5 : fastSeed 12 81 30 = 6078851988199668102 := (fast_step 11 81 30).trans (congrArg₂ Nat.add seedNode_5_10 seedNode_5_11)
theorem seedNode_3_2 : fastSeed 13 27 3 = 34296455794224974585 := (fast_step 12 27 3).trans (congrArg₂ Nat.add seedNode_4_4 seedNode_4_5)
end Erdos169F3
