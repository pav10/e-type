# Export md (the 32 of 2^(1+6)_-.2^4.A5, library chi56) and the 144 global classes from the A6h workspace (gap -L e2ws.ws).
OS := OutputTextFile("/tmp/claude-0/s/163932664219/scratchpad/a7/e2_classes.json", false); SetPrintFormattingStatus(OS, false);
AppendTo(OS, "{\"mats\":", md.mats, ",\"F\":", md.F, ",\"globs\":", globs, "}\n"); CloseStream(OS);
Print(Length(globs), " classes, ", Length(md.mats), " generators, dim ", md.dim, "\n");
QUIT;
