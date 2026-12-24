/*
 * Who may read a file that takes another's place (R/output.R,
 * .replace_whole() and .put_in_place()): the one that takes the place gets
 * the permissions and the group of the one that was there, as
 * cellucid-python's keep_access() (_whole_file.py) gives them. Base R sets
 * permissions, never a group.
 */

#include <R.h>
#include <Rinternals.h>

#ifndef _WIN32
#include <sys/stat.h>
#include <sys/types.h>
#include <unistd.h>
#endif

/*
 * `written`, about to take the place of `old`: its access is now `old`'s.
 * Nothing when no `old` is there, and on Windows, where a file has the access
 * of its folder. In a group this process may not give it (another person's
 * file), the group `written` has gets what everybody has: it was not the one
 * meant. FALSE when the permissions could not be set.
 */
SEXP cellucid_keep_access(SEXP old, SEXP written) {
#ifndef _WIN32
  /* Rf_translateChar's result is freed at the end of the call: both are used before. */
  const char *from = Rf_translateChar(STRING_ELT(old, 0));
  const char *to = Rf_translateChar(STRING_ELT(written, 0));
  struct stat was, now;
  if (stat(from, &was) != 0) return Rf_ScalarLogical(TRUE);
  if (stat(to, &now) != 0) return Rf_ScalarLogical(FALSE);
  mode_t mode = was.st_mode & 0777;
  if (now.st_gid != was.st_gid && chown(to, (uid_t)-1, was.st_gid) != 0) {
    mode = (mode & 0707) | ((mode & 0007) << 3);
  }
  /* A file system without permissions of its own (a USB stick's) gives every file the same, and refuses to set them. */
  return Rf_ScalarLogical((now.st_mode & 0777) == mode || chmod(to, mode) == 0);
#else
  return Rf_ScalarLogical(TRUE);
#endif
}
