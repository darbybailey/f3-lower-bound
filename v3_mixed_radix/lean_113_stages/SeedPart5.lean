import FastSeed
namespace Erdos169F3
set_option maxRecDepth 10000
set_option maxHeartbeats 2000000
theorem seedNode_8_160 : seedAux 8 6561 10 = 9130312237832484024 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_161 : seedAux 8 6561 2197 = 80077249112268951 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_80 : seedAux 9 2187 10 = 9210389486944752975 := (seed_step 8 2187 10).trans (congrArg₂ Nat.add seedNode_8_160 seedNode_8_161)
theorem seedNode_8_162 : seedAux 8 6561 739 = 172659438107908028 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_163 : seedAux 8 6561 2926 = 67562107607539215 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_81 : seedAux 9 2187 739 = 240221545715447243 := (seed_step 8 2187 739).trans (congrArg₂ Nat.add seedNode_8_162 seedNode_8_163)
theorem seedNode_6_40 : seedAux 10 729 10 = 9450611032660200218 := (seed_step 9 729 10).trans (congrArg₂ Nat.add seedNode_7_80 seedNode_7_81)
theorem seedNode_8_164 : seedAux 8 6561 253 = 432439284323301787 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_165 : seedAux 8 6561 2440 = 75136024849670142 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_82 : seedAux 9 2187 253 = 507575309172971929 := (seed_step 8 2187 253).trans (congrArg₂ Nat.add seedNode_8_164 seedNode_8_165)
theorem seedNode_8_166 : seedAux 8 6561 982 = 138697038176376388 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_167 : seedAux 8 6561 3169 = 64581075489575860 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_83 : seedAux 9 2187 982 = 203278113665952248 := (seed_step 8 2187 982).trans (congrArg₂ Nat.add seedNode_8_166 seedNode_8_167)
theorem seedNode_6_41 : seedAux 10 729 253 = 710853422838924177 := (seed_step 9 729 253).trans (congrArg₂ Nat.add seedNode_7_82 seedNode_7_83)
theorem seedNode_5_20 : seedAux 11 243 10 = 10161464455499124395 := (seed_step 10 243 10).trans (congrArg₂ Nat.add seedNode_6_40 seedNode_6_41)
theorem seedNode_8_168 : seedAux 8 6561 91 = 1126133457386093418 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_169 : seedAux 8 6561 2278 = 78320781553962770 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_84 : seedAux 9 2187 91 = 1204454238940056188 := (seed_step 8 2187 91).trans (congrArg₂ Nat.add seedNode_8_168 seedNode_8_169)
theorem seedNode_8_170 : seedAux 8 6561 820 = 159137966401331554 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_171 : seedAux 8 6561 3007 = 66519750370099107 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_85 : seedAux 9 2187 820 = 225657716771430661 := (seed_step 8 2187 820).trans (congrArg₂ Nat.add seedNode_8_170 seedNode_8_171)
theorem seedNode_6_42 : seedAux 10 729 91 = 1430111955711486849 := (seed_step 9 729 91).trans (congrArg₂ Nat.add seedNode_7_84 seedNode_7_85)
theorem seedNode_8_172 : seedAux 8 6561 334 = 337033416275314658 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_173 : seedAux 8 6561 2521 = 73686951173662942 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_86 : seedAux 9 2187 334 = 410720367448977600 := (seed_step 8 2187 334).trans (congrArg₂ Nat.add seedNode_8_172 seedNode_8_173)
theorem seedNode_8_174 : seedAux 8 6561 1063 = 130773758113308783 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_175 : seedAux 8 6561 3250 = 63677652498883428 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_87 : seedAux 9 2187 1063 = 194451410612192211 := (seed_step 8 2187 1063).trans (congrArg₂ Nat.add seedNode_8_174 seedNode_8_175)
theorem seedNode_6_43 : seedAux 10 729 334 = 605171778061169811 := (seed_step 9 729 334).trans (congrArg₂ Nat.add seedNode_7_86 seedNode_7_87)
theorem seedNode_5_21 : seedAux 11 243 91 = 2035283733772656660 := (seed_step 10 243 91).trans (congrArg₂ Nat.add seedNode_6_42 seedNode_6_43)
theorem seedNode_4_10 : seedAux 12 81 10 = 12196748189271781055 := (seed_step 11 81 10).trans (congrArg₂ Nat.add seedNode_5_20 seedNode_5_21)
theorem seedNode_8_176 : seedAux 8 6561 37 = 2670906156320654707 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_177 : seedAux 8 6561 2224 = 79478442285254524 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_88 : seedAux 9 2187 37 = 2750384598605909231 := (seed_step 8 2187 37).trans (congrArg₂ Nat.add seedNode_8_176 seedNode_8_177)
theorem seedNode_8_178 : seedAux 8 6561 766 = 167838998634232541 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_179 : seedAux 8 6561 2953 = 67208860428057685 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_89 : seedAux 9 2187 766 = 235047859062290226 := (seed_step 8 2187 766).trans (congrArg₂ Nat.add seedNode_8_178 seedNode_8_179)
theorem seedNode_6_44 : seedAux 10 729 37 = 2985432457668199457 := (seed_step 9 729 37).trans (congrArg₂ Nat.add seedNode_7_88 seedNode_7_89)
theorem seedNode_8_180 : seedAux 8 6561 280 = 394539053861469170 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_181 : seedAux 8 6561 2467 = 74643185336627598 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_90 : seedAux 9 2187 280 = 469182239198096768 := (seed_step 8 2187 280).trans (congrArg₂ Nat.add seedNode_8_180 seedNode_8_181)
theorem seedNode_8_182 : seedAux 8 6561 1009 = 135917564923026628 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_183 : seedAux 8 6561 3196 = 64275333223927870 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_91 : seedAux 9 2187 1009 = 200192898146954498 := (seed_step 8 2187 1009).trans (congrArg₂ Nat.add seedNode_8_182 seedNode_8_183)
theorem seedNode_6_45 : seedAux 10 729 280 = 669375137345051266 := (seed_step 9 729 280).trans (congrArg₂ Nat.add seedNode_7_90 seedNode_7_91)
theorem seedNode_5_22 : seedAux 11 243 37 = 3654807595013250723 := (seed_step 10 243 37).trans (congrArg₂ Nat.add seedNode_6_44 seedNode_6_45)
theorem seedNode_8_184 : seedAux 8 6561 118 = 879438722302959385 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_185 : seedAux 8 6561 2305 = 77761004601512905 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_92 : seedAux 9 2187 118 = 957199726904472290 := (seed_step 8 2187 118).trans (congrArg₂ Nat.add seedNode_8_184 seedNode_8_185)
theorem seedNode_8_186 : seedAux 8 6561 847 = 155197592196008308 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_187 : seedAux 8 6561 3034 = 66183585288391932 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_93 : seedAux 9 2187 847 = 221381177484400240 := (seed_step 8 2187 847).trans (congrArg₂ Nat.add seedNode_8_186 seedNode_8_187)
theorem seedNode_6_46 : seedAux 10 729 118 = 1178580904388872530 := (seed_step 9 729 118).trans (congrArg₂ Nat.add seedNode_7_92 seedNode_7_93)
theorem seedNode_8_188 : seedAux 8 6561 361 = 314699151730811193 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_189 : seedAux 8 6561 2548 = 73222942995357910 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_94 : seedAux 9 2187 361 = 387922094726169103 := (seed_step 8 2187 361).trans (congrArg₂ Nat.add seedNode_8_188 seedNode_8_189)
theorem seedNode_8_190 : seedAux 8 6561 1090 = 128388923080298860 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_8_191 : seedAux 8 6561 3277 = 63385492644206449 := by rw [seed_fast_eq]; decide +kernel
theorem seedNode_7_95 : seedAux 9 2187 1090 = 191774415724505309 := (seed_step 8 2187 1090).trans (congrArg₂ Nat.add seedNode_8_190 seedNode_8_191)
theorem seedNode_6_47 : seedAux 10 729 361 = 579696510450674412 := (seed_step 9 729 361).trans (congrArg₂ Nat.add seedNode_7_94 seedNode_7_95)
theorem seedNode_5_23 : seedAux 11 243 118 = 1758277414839546942 := (seed_step 10 243 118).trans (congrArg₂ Nat.add seedNode_6_46 seedNode_6_47)
theorem seedNode_4_11 : seedAux 12 81 37 = 5413085009852797665 := (seed_step 11 81 37).trans (congrArg₂ Nat.add seedNode_5_22 seedNode_5_23)
theorem seedNode_3_5 : seedAux 13 27 10 = 17609833199124578720 := (seed_step 12 27 10).trans (congrArg₂ Nat.add seedNode_4_10 seedNode_4_11)
end Erdos169F3
