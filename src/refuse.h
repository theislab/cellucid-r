/*
 * A refusal raised from C (src/session_codecs.c): a condition of class
 * c(`class_name`, "error", "condition") whose `code` names the rule broken,
 * as the web app names it, and whose message is `format`'s, checked against
 * its arguments by the compiler.
 */

#ifndef CELLUCID_REFUSE_H
#define CELLUCID_REFUSE_H

#include <R_ext/Error.h>

/* R's own mark of a function that never returns, where R has none. */
#ifndef NORET
#define NORET
#endif

#ifdef __GNUC__
#define CELLUCID_PRINTF(format_at, arguments_at) __attribute__((format(printf, format_at, arguments_at)))
#else
#define CELLUCID_PRINTF(format_at, arguments_at)
#endif

NORET void cellucid_refuse(const char *class_name, const char *code, const char *format, ...) CELLUCID_PRINTF(3, 4);

#endif
