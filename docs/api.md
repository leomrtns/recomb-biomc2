# Runtime API

The installed public header `biomc2/context.h` exposes the four command workflows through a reusable execution context. It returns Curupixa status values to the host application and routes diagnostics through a Curupixa runtime and an optional callback. Each execution owns its transient allocations, streams and algorithm workspaces. Link a caller with the exported `biomc2::biomc2` CMake target. [C API build guide](build.md#using-the-installed-c-api)

## Ownership and execution

Create one `biomc2_context` for an independent calculation, configure its diagnostic receiver, then call `biomc2_execute()`. The command selector chooses the sampler, summariser, tree-set comparison or random-distance utility. Arguments include a program-name element at `argv[0]`, following the corresponding command-line syntax.

```c
#include <stdio.h>
#include <biomc2/context.h>

static void
receive_message (void *user_data, unsigned int severity, const char *message)
{
  FILE *destination = user_data;
  fprintf (destination, "[%u] %s\n", severity, message);
}

int
main (void)
{
  biomc2_context *context = biomc2_context_new (1729);
  if (!context) return 1;

  biomc2_context_set_logger (context, receive_message, stderr);
  char *arguments[] = {"biomc2", "ctrl.biomc2"};
  crpx_status result = biomc2_execute (context, BIOMC2_SAMPLER,
                                      2, arguments, "/path/to/run");
  biomc2_context_free (context);
  return result == CRPX_OK ? 0 : 1;
}
```

The execution directory is the base for relative input and output paths. Passing `NULL` selects the process's current directory. A call resolves its paths without changing the process working directory, allowing callers to run separate contexts in separate directories. Output files created before a failed call can contain partial results. Callers can inspect and retain those files according to their workflow.

| Function | Contract |
| --- | --- |
| `biomc2_context_new(seed)` | Allocate an idle context and Curupixa runtime. A nonzero seed is reproducible. Zero requests operating-system entropy. Return `NULL` if allocation or runtime initialisation fails. |
| `biomc2_context_free(context)` | Release an idle context. Join all workers and finish callbacks before releasing it. |
| `biomc2_context_set_logger(context, callback, data)` | Configure the synchronous receiver and opaque caller data while the context is idle. The caller owns `data`. |
| `biomc2_context_runtime(context)` | Borrow the context's Curupixa runtime for logger configuration. The context retains ownership. |
| `biomc2_execute(context, command, argc, argv, directory)` | Run the selected command and return a `crpx_status`. Restart the calculation's effective seeded stream for each call and release call-owned resources on failure. |

| Selector | Command-line arguments after `argv[0]` |
| --- | --- |
| `BIOMC2_SAMPLER` | `[config_file]`, `--config FILE` and explicit sampler options. |
| `BIOMC2_SUMMARY` | `posterior_trees posterior_distances [guide_trees]` |
| `BIOMC2_SPRDIST` | `trees_1 trees_2 [dspr\|rf\|hdist]` |
| `BIOMC2_DISTANCE` | `tree_file number_of_replicates` |

The sampler accepts YAML, legacy controls and command-line overrides through the same execution entry point. Configuration precedence is defaults, file and CLI overrides. Information options such as `--help`, `--version` and `--print-config` deliver text through the logger callback. [Configuration and CLI](configuration.md)

## Diagnostics

`biomc2_log_callback` receives the caller data pointer, a `CRPX_LOGLEVEL_*` severity and a message. The message is valid for the callback's duration. Copy it before returning if the host needs to retain it. Receivers run synchronously in the invoking thread and must return normally.

The receiver can collect errors, warnings and informational output for a user interface or language binding. Text normally written to the command's standard output is delivered at INFO level during API execution. Curupixa's borrowed runtime provides its standard log filtering, destination and sticky-error controls. Configure that runtime through the documented Curupixa functions. [Curupixa logger](https://github.com/leomrtns/curupixa/blob/main/include/curupixa/global/lowlevel.h)

Historical internal routines assume that a fatal parser, allocation or file error stops the current calculation. The execution boundary preserves that assumption while transferring control back to the caller with an error status. The boundary then closes tracked streams and releases transient resources. Applications should use the public context entry point to obtain this recovery behaviour.

## Concurrency and repeatability

Use a distinct context and output directory for every concurrent calculation. The context owns its random stream and runtime. Scratch storage belongs to the current execution or thread. A logger callback may synchronously invoke a different context. Concurrent or nested execution of the same context returns `CRPX_ERROR_INVALID_ARGUMENT`.

All commands use fixed relative output filenames, including `post.tree`, `post.dist` and `breakpoint-profile.tsv`. Separate execution directories give independent calculations separate output files. The caller must also ensure that input files remain stable while a calculation reads them.

The context seed supplies the default for each call. An explicit sampler seed in a configuration or CLI option overrides it for that execution. Explicit sampler seed zero is deterministic. `biomc2_context_new(0)` obtains an entropy-derived seed once and retains it for repeatable calls through that context. Reusing a context with identical inputs and effective seed reproduces its random draws for a given implementation and Curupixa revision. The current dependency follows upstream `main`, so record the actual dependency commit and generator with published results. [Curupixa integration](curupixa.md)

Context configuration and release require an idle context. The borrowed Curupixa pointer is valid until its owning context is freed. Sharing a runtime destination between independent contexts can interleave their messages. Synchronise the receiver's own shared data when several threads use it.
