/*
 * TCP_NODELAY on the viewer server's listening socket (R/viewer-api.R,
 * .bind_viewer()). httpuv writes an answer's headers and its body as separate
 * writes and leaves Nagle's algorithm on, so a body's last segment waits
 * until the browser acknowledges the headers, which it delays by about 40 ms:
 * every answer on a kept-alive connection took that long. cellucid-python's
 * server turns the algorithm off for the same reason
 * (disable_nagle_algorithm, anndata_server.py).
 *
 * httpuv gives no way to set an option on its sockets. A connection accepted
 * on Linux, macOS and the BSDs takes TCP_NODELAY from the socket it was
 * accepted on, so it is set there once, before the address is given to
 * anyone. The socket is found among this process's open descriptors
 * (/dev/fd) by what it is: a TCP socket on the viewer's port with no peer.
 * The connections it accepted share its port but have one, and having no
 * peer is what every one of these systems reports alike: macOS answers no
 * query of SO_ACCEPTCONN.
 * Windows lists no process's sockets, so the answers there stay as httpuv
 * sends them.
 */

#include <R.h>
#include <Rinternals.h>

#if !defined(_WIN32)
#include <dirent.h>
#include <errno.h>
#include <netinet/in.h>
#include <netinet/tcp.h>
#include <stdlib.h>
#include <sys/socket.h>
#include <sys/types.h>

/* The port a listening TCP socket listens on; -1 for any other descriptor. */
static int listening_port(int descriptor) {
  int type = 0;
  socklen_t size = sizeof(type);
  if (getsockopt(descriptor, SOL_SOCKET, SO_TYPE, &type, &size) != 0 || type != SOCK_STREAM) return -1;
  struct sockaddr_storage address;
  size = sizeof(address);
  if (getpeername(descriptor, (struct sockaddr *)&address, &size) == 0 || errno != ENOTCONN) return -1;
  size = sizeof(address);
  if (getsockname(descriptor, (struct sockaddr *)&address, &size) != 0) return -1;
  if (address.ss_family == AF_INET) return ntohs(((struct sockaddr_in *)&address)->sin_port);
  if (address.ss_family == AF_INET6) return ntohs(((struct sockaddr_in6 *)&address)->sin6_port);
  return -1;
}
#endif

/* Set TCP_NODELAY on this process's listening socket on `port`. Returns
 * whether it was set already; NA where no such socket was found. */
SEXP cellucid_listener_nodelay(SEXP port) {
  int wanted = asInteger(port), before = NA_LOGICAL;
#if defined(_WIN32)
  (void)wanted;
#else
  DIR *open_descriptors = opendir("/dev/fd");
  if (open_descriptors == NULL) return ScalarLogical(NA_LOGICAL);
  struct dirent *entry;
  while ((entry = readdir(open_descriptors)) != NULL) {
    char *end;
    long descriptor = strtol(entry->d_name, &end, 10);
    if (end == entry->d_name || *end != '\0') continue;
    if (listening_port((int)descriptor) != wanted) continue;
    int on = 0;
    socklen_t size = sizeof(on);
    if (getsockopt((int)descriptor, IPPROTO_TCP, TCP_NODELAY, &on, &size) != 0) continue;
    before = on != 0;
    on = 1;
    setsockopt((int)descriptor, IPPROTO_TCP, TCP_NODELAY, &on, sizeof(on));
  }
  closedir(open_descriptors);
#endif
  return ScalarLogical(before);
}
