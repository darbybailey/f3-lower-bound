import FastSeed
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
private lemma fast_step (k m v : ℕ) : fastSeed (k+1) m v = fastSeed k (m*3) v + fastSeed k (m*3) (v+m) := rfl
theorem seedNode_8_96 : fastSeed 8 6561 12 = 7731705195664388400 := by decide +kernel
theorem seedNode_8_97 : fastSeed 8 6561 2199 = 80032420163991135 := by decide +kernel
theorem seedNode_7_48 : fastSeed 9 2187 12 = 7811737615828379535 := (fast_step 8 2187 12).trans (congrArg₂ Nat.add seedNode_8_96 seedNode_8_97)
theorem seedNode_8_98 : fastSeed 8 6561 741 = 172290482403760318 := by decide +kernel
theorem seedNode_8_99 : fastSeed 8 6561 2928 = 67535737191147002 := by decide +kernel
theorem seedNode_7_49 : fastSeed 9 2187 741 = 239826219594907320 := (fast_step 8 2187 741).trans (congrArg₂ Nat.add seedNode_8_98 seedNode_8_99)
theorem seedNode_6_24 : fastSeed 10 729 12 = 8051563835423286855 := (fast_step 9 729 12).trans (congrArg₂ Nat.add seedNode_7_48 seedNode_7_49)
theorem seedNode_8_100 : fastSeed 8 6561 255 = 429358196586074074 := by decide +kernel
theorem seedNode_8_101 : fastSeed 8 6561 2442 = 75099170925897596 := by decide +kernel
theorem seedNode_7_50 : fastSeed 9 2187 255 = 504457367511971670 := (fast_step 8 2187 255).trans (congrArg₂ Nat.add seedNode_8_100 seedNode_8_101)
theorem seedNode_8_102 : fastSeed 8 6561 984 = 138486025991355495 := by decide +kernel
theorem seedNode_8_103 : fastSeed 8 6561 3171 = 64558266295310303 := by decide +kernel
theorem seedNode_7_51 : fastSeed 9 2187 984 = 203044292286665798 := (fast_step 8 2187 984).trans (congrArg₂ Nat.add seedNode_8_102 seedNode_8_103)
theorem seedNode_6_25 : fastSeed 10 729 255 = 707501659798637468 := (fast_step 9 729 255).trans (congrArg₂ Nat.add seedNode_7_50 seedNode_7_51)
theorem seedNode_5_12 : fastSeed 11 243 12 = 8759065495221924323 := (fast_step 10 243 12).trans (congrArg₂ Nat.add seedNode_6_24 seedNode_6_25)
theorem seedNode_8_104 : fastSeed 8 6561 93 = 1103001197747564778 := by decide +kernel
theorem seedNode_8_105 : fastSeed 8 6561 2280 = 78278891533842811 := by decide +kernel
theorem seedNode_7_52 : fastSeed 9 2187 93 = 1181280089281407589 := (fast_step 8 2187 93).trans (congrArg₂ Nat.add seedNode_8_104 seedNode_8_105)
theorem seedNode_8_106 : fastSeed 8 6561 822 = 158837347235601985 := by decide +kernel
theorem seedNode_8_107 : fastSeed 8 6561 3009 = 66494660923244110 := by decide +kernel
theorem seedNode_7_53 : fastSeed 9 2187 822 = 225332008158846095 := (fast_step 8 2187 822).trans (congrArg₂ Nat.add seedNode_8_106 seedNode_8_107)
theorem seedNode_6_26 : fastSeed 10 729 93 = 1406612097440253684 := (fast_step 9 729 93).trans (congrArg₂ Nat.add seedNode_7_52 seedNode_7_53)
theorem seedNode_8_108 : fastSeed 8 6561 336 = 335256665032761051 := by decide +kernel
theorem seedNode_8_109 : fastSeed 8 6561 2523 = 73652264669522946 := by decide +kernel
theorem seedNode_7_54 : fastSeed 9 2187 336 = 408908929702283997 := (fast_step 8 2187 336).trans (congrArg₂ Nat.add seedNode_8_108 seedNode_8_109)
theorem seedNode_8_110 : fastSeed 8 6561 1065 = 130593050959089067 := by decide +kernel
theorem seedNode_8_111 : fastSeed 8 6561 3252 = 63655860854065921 := by decide +kernel
theorem seedNode_7_55 : fastSeed 9 2187 1065 = 194248911813154988 := (fast_step 8 2187 1065).trans (congrArg₂ Nat.add seedNode_8_110 seedNode_8_111)
theorem seedNode_6_27 : fastSeed 10 729 336 = 603157841515438985 := (fast_step 9 729 336).trans (congrArg₂ Nat.add seedNode_7_54 seedNode_7_55)
theorem seedNode_5_13 : fastSeed 11 243 93 = 2009769938955692669 := (fast_step 10 243 93).trans (congrArg₂ Nat.add seedNode_6_26 seedNode_6_27)
theorem seedNode_4_6 : fastSeed 12 81 12 = 10768835434177616992 := (fast_step 11 81 12).trans (congrArg₂ Nat.add seedNode_5_12 seedNode_5_13)
theorem seedNode_8_112 : fastSeed 8 6561 39 = 2539321605329610678 := by decide +kernel
theorem seedNode_8_113 : fastSeed 8 6561 2226 = 79434628209872849 := by decide +kernel
theorem seedNode_7_56 : fastSeed 9 2187 39 = 2618756233539483527 := (fast_step 8 2187 39).trans (congrArg₂ Nat.add seedNode_8_112 seedNode_8_113)
theorem seedNode_8_114 : fastSeed 8 6561 768 = 167495233337104769 := by decide +kernel
theorem seedNode_8_115 : fastSeed 8 6561 2955 = 67182928450441188 := by decide +kernel
theorem seedNode_7_57 : fastSeed 9 2187 768 = 234678161787545957 := (fast_step 8 2187 768).trans (congrArg₂ Nat.add seedNode_8_114 seedNode_8_115)
theorem seedNode_6_28 : fastSeed 10 729 39 = 2853434395327029484 := (fast_step 9 729 39).trans (congrArg₂ Nat.add seedNode_7_56 seedNode_7_57)
theorem seedNode_8_116 : fastSeed 8 6561 282 = 392018793846874969 := by decide +kernel
theorem seedNode_8_117 : fastSeed 8 6561 2469 = 74607077233686386 := by decide +kernel
theorem seedNode_7_58 : fastSeed 9 2187 282 = 466625871080561355 := (fast_step 8 2187 282).trans (congrArg₂ Nat.add seedNode_8_116 seedNode_8_117)
theorem seedNode_8_118 : fastSeed 8 6561 1011 = 135717465053852666 := by decide +kernel
theorem seedNode_8_119 : fastSeed 8 6561 3198 = 64252871585807081 := by decide +kernel
theorem seedNode_7_59 : fastSeed 9 2187 1011 = 199970336639659747 := (fast_step 8 2187 1011).trans (congrArg₂ Nat.add seedNode_8_118 seedNode_8_119)
theorem seedNode_6_29 : fastSeed 10 729 282 = 666596207720221102 := (fast_step 9 729 282).trans (congrArg₂ Nat.add seedNode_7_58 seedNode_7_59)
theorem seedNode_5_14 : fastSeed 11 243 39 = 3520030603047250586 := (fast_step 10 243 39).trans (congrArg₂ Nat.add seedNode_6_28 seedNode_6_29)
theorem seedNode_8_120 : fastSeed 8 6561 120 = 865543382267444588 := by decide +kernel
theorem seedNode_8_121 : fastSeed 8 6561 2307 = 77720027025912592 := by decide +kernel
theorem seedNode_7_60 : fastSeed 9 2187 120 = 943263409293357180 := (fast_step 8 2187 120).trans (congrArg₂ Nat.add seedNode_8_120 seedNode_8_121)
theorem seedNode_8_122 : fastSeed 8 6561 849 = 154915528962633076 := by decide +kernel
theorem seedNode_8_123 : fastSeed 8 6561 3036 = 66158900737798481 := by decide +kernel
theorem seedNode_7_61 : fastSeed 9 2187 849 = 221074429700431557 := (fast_step 8 2187 849).trans (congrArg₂ Nat.add seedNode_8_122 seedNode_8_123)
theorem seedNode_6_30 : fastSeed 10 729 120 = 1164337838993788737 := (fast_step 9 729 120).trans (congrArg₂ Nat.add seedNode_7_60 seedNode_7_61)
theorem seedNode_8_124 : fastSeed 8 6561 363 = 313176173715133779 := by decide +kernel
theorem seedNode_8_125 : fastSeed 8 6561 2550 = 73188934224519797 := by decide +kernel
theorem seedNode_7_62 : fastSeed 9 2187 363 = 386365107939653576 := (fast_step 8 2187 363).trans (congrArg₂ Nat.add seedNode_8_124 seedNode_8_125)
theorem seedNode_8_126 : fastSeed 8 6561 1092 = 128216853942927735 := by decide +kernel
theorem seedNode_8_127 : fastSeed 8 6561 3279 = 63364023980620983 := by decide +kernel
theorem seedNode_7_63 : fastSeed 9 2187 1092 = 191580877923548718 := (fast_step 8 2187 1092).trans (congrArg₂ Nat.add seedNode_8_126 seedNode_8_127)
theorem seedNode_6_31 : fastSeed 10 729 363 = 577945985863202294 := (fast_step 9 729 363).trans (congrArg₂ Nat.add seedNode_7_62 seedNode_7_63)
theorem seedNode_5_15 : fastSeed 11 243 120 = 1742283824856991031 := (fast_step 10 243 120).trans (congrArg₂ Nat.add seedNode_6_30 seedNode_6_31)
theorem seedNode_4_7 : fastSeed 12 81 39 = 5262314427904241617 := (fast_step 11 81 39).trans (congrArg₂ Nat.add seedNode_5_14 seedNode_5_15)
theorem seedNode_3_3 : fastSeed 13 27 12 = 16031149862081858609 := (fast_step 12 27 12).trans (congrArg₂ Nat.add seedNode_4_6 seedNode_4_7)
end Erdos169F3
