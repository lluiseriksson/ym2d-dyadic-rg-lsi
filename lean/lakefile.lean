import Lake
open Lake DSL

package YM2DDyadicRG where
  moreLeanArgs := #["-DwarningAsError=true"]

@[default_target]
lean_lib YM2DDyadicRG where
  roots := #[`YM2DDyadicRG]
