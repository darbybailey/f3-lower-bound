import FastSeed
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
private lemma fast_step (k m v : ℕ) : fastSeed (k+1) m v = fastSeed k (m*3) v + fastSeed k (m*3) (v+m) := rfl
theorem seedNode_8_128 : fastSeed 8 6561 1 = 50039428579860140185 := by decide +kernel
theorem seedNode_8_129 : fastSeed 8 6561 2188 = 80279930890912542 := by decide +kernel
theorem seedNode_7_64 : fastSeed 9 2187 1 = 50119708510751052727 := (fast_step 8 2187 1).trans (congrArg₂ Nat.add seedNode_8_128 seedNode_8_129)
theorem seedNode_8_130 : fastSeed 8 6561 730 = 174344431091313796 := by decide +kernel
theorem seedNode_8_131 : fastSeed 8 6561 2917 = 67681183188039166 := by decide +kernel
theorem seedNode_7_65 : fastSeed 9 2187 730 = 242025614279352962 := (fast_step 8 2187 730).trans (congrArg₂ Nat.add seedNode_8_130 seedNode_8_131)
theorem seedNode_6_32 : fastSeed 10 729 1 = 50361734125030405689 := (fast_step 9 729 1).trans (congrArg₂ Nat.add seedNode_7_64 seedNode_7_65)
theorem seedNode_8_132 : fastSeed 8 6561 244 = 446925646957412399 := by decide +kernel
theorem seedNode_8_133 : fastSeed 8 6561 2431 = 75302565160570017 := by decide +kernel
theorem seedNode_7_66 : fastSeed 9 2187 244 = 522228212117982416 := (fast_step 8 2187 244).trans (congrArg₂ Nat.add seedNode_8_132 seedNode_8_133)
theorem seedNode_8_134 : fastSeed 8 6561 973 = 139657115339399705 := by decide +kernel
theorem seedNode_8_135 : fastSeed 8 6561 3160 = 64684040418299150 := by decide +kernel
theorem seedNode_7_67 : fastSeed 9 2187 973 = 204341155757698855 := (fast_step 8 2187 973).trans (congrArg₂ Nat.add seedNode_8_134 seedNode_8_135)
theorem seedNode_6_33 : fastSeed 10 729 244 = 726569367875681271 := (fast_step 9 729 244).trans (congrArg₂ Nat.add seedNode_7_66 seedNode_7_67)
theorem seedNode_5_16 : fastSeed 11 243 1 = 51088303492906086960 := (fast_step 10 243 1).trans (congrArg₂ Nat.add seedNode_6_32 seedNode_6_33)
theorem seedNode_8_136 : fastSeed 8 6561 82 = 1244021111460922267 := by decide +kernel
theorem seedNode_8_137 : fastSeed 8 6561 2269 = 78510141422338717 := by decide +kernel
theorem seedNode_7_68 : fastSeed 9 2187 82 = 1322531252883260984 := (fast_step 8 2187 82).trans (congrArg₂ Nat.add seedNode_8_136 seedNode_8_137)
theorem seedNode_8_138 : fastSeed 8 6561 811 = 160508823192363873 := by decide +kernel
theorem seedNode_8_139 : fastSeed 8 6561 2998 = 66633030142762336 := by decide +kernel
theorem seedNode_7_69 : fastSeed 9 2187 811 = 227141853335126209 := (fast_step 8 2187 811).trans (congrArg₂ Nat.add seedNode_8_138 seedNode_8_139)
theorem seedNode_6_34 : fastSeed 10 729 82 = 1549673106218387193 := (fast_step 9 729 82).trans (congrArg₂ Nat.add seedNode_7_68 seedNode_7_69)
theorem seedNode_8_140 : fastSeed 8 6561 325 = 345297823156620494 := by decide +kernel
theorem seedNode_8_141 : fastSeed 8 6561 2512 = 73843673982555293 := by decide +kernel
theorem seedNode_7_70 : fastSeed 9 2187 325 = 419141497139175787 := (fast_step 8 2187 325).trans (congrArg₂ Nat.add seedNode_8_140 seedNode_8_141)
theorem seedNode_8_142 : fastSeed 8 6561 1054 = 131595237774968047 := by decide +kernel
theorem seedNode_8_143 : fastSeed 8 6561 3241 = 63776015456601577 := by decide +kernel
theorem seedNode_7_71 : fastSeed 9 2187 1054 = 195371253231569624 := (fast_step 8 2187 1054).trans (congrArg₂ Nat.add seedNode_8_142 seedNode_8_143)
theorem seedNode_6_35 : fastSeed 10 729 325 = 614512750370745411 := (fast_step 9 729 325).trans (congrArg₂ Nat.add seedNode_7_70 seedNode_7_71)
theorem seedNode_5_17 : fastSeed 11 243 82 = 2164185856589132604 := (fast_step 10 243 82).trans (congrArg₂ Nat.add seedNode_6_34 seedNode_6_35)
theorem seedNode_4_8 : fastSeed 12 81 1 = 53252489349495219564 := (fast_step 11 81 1).trans (congrArg₂ Nat.add seedNode_5_16 seedNode_5_17)
theorem seedNode_8_144 : fastSeed 8 6561 28 = 3487628323775500874 := by decide +kernel
theorem seedNode_8_145 : fastSeed 8 6561 2215 = 79676523323741366 := by decide +kernel
theorem seedNode_7_72 : fastSeed 9 2187 28 = 3567304847099242240 := (fast_step 8 2187 28).trans (congrArg₂ Nat.add seedNode_8_144 seedNode_8_145)
theorem seedNode_8_146 : fastSeed 8 6561 757 = 169408112837340736 := by decide +kernel
theorem seedNode_8_147 : fastSeed 8 6561 2944 = 67325952170402145 := by decide +kernel
theorem seedNode_7_73 : fastSeed 9 2187 757 = 236734065007742881 := (fast_step 8 2187 757).trans (congrArg₂ Nat.add seedNode_8_146 seedNode_8_147)
theorem seedNode_6_36 : fastSeed 10 729 28 = 3804038912106985121 := (fast_step 9 729 28).trans (congrArg₂ Nat.add seedNode_7_72 seedNode_7_73)
theorem seedNode_8_148 : fastSeed 8 6561 271 = 406337948995286677 := by decide +kernel
theorem seedNode_8_149 : fastSeed 8 6561 2458 = 74806347147279622 := by decide +kernel
theorem seedNode_7_74 : fastSeed 9 2187 271 = 481144296142566299 := (fast_step 8 2187 271).trans (congrArg₂ Nat.add seedNode_8_148 seedNode_8_149)
theorem seedNode_8_150 : fastSeed 8 6561 1000 = 136827714973092585 := by decide +kernel
theorem seedNode_8_151 : fastSeed 8 6561 3187 = 64376726226105162 := by decide +kernel
theorem seedNode_7_75 : fastSeed 9 2187 1000 = 201204441199197747 := (fast_step 8 2187 1000).trans (congrArg₂ Nat.add seedNode_8_150 seedNode_8_151)
theorem seedNode_6_37 : fastSeed 10 729 271 = 682348737341764046 := (fast_step 9 729 271).trans (congrArg₂ Nat.add seedNode_7_74 seedNode_7_75)
theorem seedNode_5_18 : fastSeed 11 243 28 = 4486387649448749167 := (fast_step 10 243 28).trans (congrArg₂ Nat.add seedNode_6_36 seedNode_6_37)
theorem seedNode_8_152 : fastSeed 8 6561 109 = 948218221712117356 := by decide +kernel
theorem seedNode_8_153 : fastSeed 8 6561 2296 = 77946229179529523 := by decide +kernel
theorem seedNode_7_76 : fastSeed 9 2187 109 = 1026164450891646879 := (fast_step 8 2187 109).trans (congrArg₂ Nat.add seedNode_8_152 seedNode_8_153)
theorem seedNode_8_154 : fastSeed 8 6561 838 = 156483273246004196 := by decide +kernel
theorem seedNode_8_155 : fastSeed 8 6561 3025 = 66295033276748696 := by decide +kernel
theorem seedNode_7_77 : fastSeed 9 2187 838 = 222778306522752892 := (fast_step 8 2187 838).trans (congrArg₂ Nat.add seedNode_8_154 seedNode_8_155)
theorem seedNode_6_38 : fastSeed 10 729 109 = 1248942757414399771 := (fast_step 9 729 109).trans (congrArg₂ Nat.add seedNode_7_76 seedNode_7_77)
theorem seedNode_8_156 : fastSeed 8 6561 352 = 321765423219605002 := by decide +kernel
theorem seedNode_8_157 : fastSeed 8 6561 2539 = 73376596406097879 := by decide +kernel
theorem seedNode_7_78 : fastSeed 9 2187 352 = 395142019625702881 := (fast_step 8 2187 352).trans (congrArg₂ Nat.add seedNode_8_156 seedNode_8_157)
theorem seedNode_8_158 : fastSeed 8 6561 1081 = 129170930988217015 := by decide +kernel
theorem seedNode_8_159 : fastSeed 8 6561 3268 = 63482395014724796 := by decide +kernel
theorem seedNode_7_79 : fastSeed 9 2187 1081 = 192653326002941811 := (fast_step 8 2187 1081).trans (congrArg₂ Nat.add seedNode_8_158 seedNode_8_159)
theorem seedNode_6_39 : fastSeed 10 729 352 = 587795345628644692 := (fast_step 9 729 352).trans (congrArg₂ Nat.add seedNode_7_78 seedNode_7_79)
theorem seedNode_5_19 : fastSeed 11 243 109 = 1836738103043044463 := (fast_step 10 243 109).trans (congrArg₂ Nat.add seedNode_6_38 seedNode_6_39)
theorem seedNode_4_9 : fastSeed 12 81 28 = 6323125752491793630 := (fast_step 11 81 28).trans (congrArg₂ Nat.add seedNode_5_18 seedNode_5_19)
theorem seedNode_3_4 : fastSeed 13 27 1 = 59575615101987013194 := (fast_step 12 27 1).trans (congrArg₂ Nat.add seedNode_4_8 seedNode_4_9)
end Erdos169F3
