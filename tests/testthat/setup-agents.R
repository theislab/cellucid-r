# The agents folder of this test run, never the user's: agent access is on
# in it (made as cellucid_mcp() makes it when it starts), so every viewer a
# test starts is published there (R/agent-link.R). Child processes
# (cellucid_mcp() run over stdio, Python's cellucid mcp) inherit it.
Sys.setenv(CELLUCID_AGENTS_DIR = normalizePath(file.path(tempdir(), "cellucid-agents"), winslash = "/", mustWork = FALSE))
cellucid:::.agents_private_folder()
