# Source and method reference

This reference covers the C implementation, including the internal functions used by the four command-line workflows. The supported embedding boundary is the context API. Internal structures expose proposal buffers, node IDs and ownership relationships that callers must preserve. The mathematical derivations and scientific sources are given in the methods guide. [Context API](api.md) [Statistical methods](methods.md) [References](references.md)

The notation below uses $n$ taxa, $L$ alignment positions, $H$ represented site patterns, $S$ candidate segments and $J$ compact posterior draws. Tree IDs, array indices and boundary indices are zero-based internally. Printed tree IDs and NEXUS translation IDs are one-based. A topology interval has inclusive `first_segment` and `last_segment` endpoints.

## Ownership and failure conventions

Constructor results belong to their caller until destruction or transfer to a containing object. Most numerical and parsing routines accept already validated internal objects and mutate their workspace. They report unrecoverable local errors through `biomc2_error()`. The `biomc2_execute()` boundary intercepts those errors, releases registered resources and returns a status to the host. Calls outside that boundary retain the legacy terminal error behaviour. Individual low-level helpers can also return an explicit sentinel, documented below.

Independent contexts and their analysis objects may run concurrently. Mutable trees, workspaces, reference counts and contexts belong to one calculation at a time. Reference-counted split dimensions can be shared among the bitsets owned by one analysis. Returning a tree string transfers its allocated buffer to the caller. NEXUS taxon-label ownership has historical transfers between parser objects and chain or summary objects, so internal destructors must be used with the corresponding construction path.

## Public and internal headers

| Header | Types, dimensions and contracts |
| --- | --- |
| `curupixa_bridge.h` | Stable ID maps and adjacency scratch between the sampler representation and a canonical upstream tree. |
| `context.h` | Opaque `biomc2_context`, command selector, synchronous diagnostic receiver and checked execution boundary. The host owns each context and keeps callback data alive during execution. |
| `biomc2.h` | Allocation, stream, formatting and error helpers used across modules. Also declares the private resource-ledger helpers used by adapters. |
| `biomc2_rng.h` | Owned random-stream handle, explicit seeding and uniform draws. The thread-local `random_number` binding supports the internal proposal interfaces. |
| `bipartition.h` | Owned bit vectors and shared, reference-counted `bipsize` dimensions. Bit capacity is fixed at construction while the active taxon count may shrink. |
| `topology.h` | Binary topology nodes, leaf-root representation, proposal undo pointers, distance selection and node-remapping interfaces, plus a Curupixa distance workspace and lazy proposal adapter. A tree with $n$ taxa has $2n-2$ stored nodes. |
| `nexus.h` | Parsed alignment, tree and treespace records, label mapping and NEXUS/Newick helpers. Dimensions in files are validated before downstream use. |
| `phylogeny.h` | Segment parameters, immutable tip observations, pattern weights, compatibility selectors and an opaque Curupixa likelihood session. |
| `likelihood.h` | HKY parameter staging, upstream session evaluation, scalar acceptance and session cleanup. |
| `linked_topol.h` | Pool of topology intervals, available records, fixed proposal backups and the chain-owned NNI/SPR proposal selector. |
| `spr.h` | In-place unrooted SPR/NNI proposals, repeated-move utilities and stored undo-node contracts. |
| `chain_data.h` | One chain's segment array, topology list, priors, tuning controls, cached factorials, file handles and acceptance function pointers. |
| `sampler_config.h` | Owned typed sampler configuration, command action and shared CLI/file-loading interfaces. Path strings belong to the configuration and both chains borrow its resolved values during construction. |
| `update_chain.h` | Continuous-parameter and topology-block proposal entry points and acceptance counters. |
| `run_sampler.h` | The file-driven coupled-chain sampling workflow. |
| `convergence.h` | Per-reference topology/boundary return counters and scaled-regeneration-quantile accumulators. |
| `empirical_frequency.h` | Compatibility histogram entries with integer values and weights, ordering helpers and mode queries. |
| `hashtable.h` | Curupixa-backed mapping of taxon strings to integer IDs and the compatibility lookup sentinel. |
| `summary.h` | Compact weighted posterior draws, topology distributions, breakpoint mosaics, location losses and weighted TSV exporters. |

## Runtime and workflow boundaries

### `context.c`

A context retains its Curupixa runtime and seed. One execution borrows its argument strings and directory for the duration of the call. The resource ledger registers allocations, streams and Curupixa-owned objects with their destructors. Composite owners release borrowed-object dependencies in order even though ledger buckets are unordered. It uses 4096 pointer-hash buckets, so registration and removal have expected constant cost. Recovery is local to the invocation's `setjmp` boundary. [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/context.c)

| Function | Operation and contract |
| --- | --- |
| `biomc2_context_new()` | Allocate an idle context and initialise its Curupixa runtime. Return `NULL` if allocation or runtime initialisation fails. |
| `biomc2_context_free()` | Release an idle context and its retained runtime. The host must complete all worker calls first. |
| `biomc2_context_set_logger()` | Store a synchronous host callback and its borrowed user-data pointer in an idle context. |
| `biomc2_context_runtime()` | Borrow the Curupixa runtime for logger configuration while retaining context ownership. |
| `biomc2_execute()` | Validate arguments, reserve the context, bind thread-local state, run a selected workflow, clean resources and restore the previous binding and status handler. |
| `resource_bucket()` | Hash an allocation's numeric address into the bounded ledger. |
| `detach_resource()` | Remove and return the ledger node for an address. Return `NULL` when the address has no active record. |
| `attach_resource()` | Place an existing ownership record into its address bucket, including when preserving a failed reallocation's old storage. |
| `biomc2_track_resource()` | Register an allocation or foreign object with its destructor. A ledger-allocation failure destroys the just-supplied object before raising recovery. |
| `biomc2_forget_resource()` | Remove the ownership record without destroying the object. |
| `biomc2_free()` | Forget an ordinary heap allocation and release it. |
| `release_resources()` | Destroy every remaining registered object at the end of an execution, including after partial construction fails. |
| `deliver_message()` | Route one complete message through the Curupixa logger and the optional host callback. |
| `log_variadic()` | Format a diagnostic using a small stack buffer or an exact-length heap buffer, and return the formatted character count. |
| `biomc2_printf()` | Route standard-output text as an INFO message. |
| `biomc2_fprintf()` | Route stdout/stderr through diagnostic delivery and preserve ordinary `vfprintf()` behaviour for other streams. |
| `status_message()` | Adapt a Curupixa status diagnostic to the active runtime logger and host receiver. The callback itself returns normally. |
| `biomc2_current_seed()` | Return the active context seed for the internal random-stream adapter. |
| `biomc2_context_malloc()`, `biomc2_context_realloc()` | Use Curupixa allocation helpers and maintain the call-owned ledger. Allocation failure raises recovery. |
| `biomc2_context_fopen()` | Resolve a relative path against the execution directory, open it and register the stream. Absolute paths retain their spelling. |
| `close_stream()` | Release a registered stream during ledger cleanup. |
| `biomc2_fclose()` | Forget and close a stream, converting close/write failure to an I/O error at the execution boundary. |
| `biomc2_fflush()` | Flush an output stream and raise an I/O error if the buffered write fails. |
| `biomc2_context_verror()` | Format and deliver an ERROR from an already-open variadic argument list. Return normally so the originating function can close its argument list. |
| `biomc2_context_fail()` | Recover to the execution boundary with the supplied status after diagnostic formatting finishes. Without an active boundary it terminates with failure. |

### `cli.c` and command entry files

The CLI wrapper creates a context, configures diagnostic formatting and converts a checked workflow result into the process exit status. The internal command entry points retain the command's argument convention, including the program name at `argv[0]`. [CLI source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/cli.c)

| File and functions | Operation and output |
| --- | --- |
| `cli.c` — `main()`, `print_message()` | Dispatch the executable's configured command. Preserve stdout tables and stderr diagnostics through the callback. Return failure if writing or flushing either stream fails, including redirected configuration exports. |
| `main.c` — `biomc2_sampler_main()` | Resolve CLI/file options, execute help/version/configuration-print actions or prepare the selected seed and invoke `run_sampler_from_config()`. |
| `main_distance.c` — `biomc2_distance_main()` | Read initial trees, repeatedly apply random SPR moves, and write applied/estimated distances and `spr.trees`. |
| `main_sprdist.c` — `biomc2_sprdist_main()` | Read two tree collections, align taxon IDs, compact duplicates and compare the collections using the selected metric. |
| `main_sprdist.c` — `remove_duplicate_trees()` | Compact equal topologies in place and store each retained tree's multiplicity in `tfreq`. Return the number of distinct trees. |
| `main_sprdist.c` — `summarise_treespace()` | Accumulate a dynamically sized distance histogram with pair weights `tfreq1*tfreq2`. For dSPR, also write weighted pruned-leaf frequencies. |
| `main_summary.c` — `biomc2_summary_main()` | Read posterior files, export the profile and global posterior distributions, create two mosaic estimates, write summary outputs and optionally compare guide trees. |
| `main_summary.c` — `print_mosaic_tree_frequencies()` | Write per-segment MAP and second-ranked topology frequencies, estimated mosaic boundaries and the referenced NEXUS trees. |
| `main_summary.c` — `print_recombinant_leaves()` | Compare adjacent MAP trees with prune recording, write candidate sequence totals and `mosaicTrees-MAP.tre`. |
| `main_summary.c` — `print_centroid_mosaic_AISMpaper()` | Emit the historical compact `OUTMOSAIC` and `OUTPOSTFREQ` text representation. |
| `main_summary.c` — `print_guidetree_index()` | Align guide-tree taxa to the posterior and print each guide topology's compact index, or the out-of-range missing index. |
| `main_distance_original.c` — `main()` | Historical distance experiment retained in the source tree. Current build targets use `main_distance.c`. |

## General utilities and reusable adapters

### `biomc2.c`

The utility layer supplies consistent allocation and diagnostic handling for the internal modules. `biomc2_getline()` retains the parser's line-oriented conventions, including carriage-return conversion and a partial final line. Its caller owns the resized line buffer. [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/biomc2.c)

| Function | Operation and contract |
| --- | --- |
| `biomc2_malloc()`, `biomc2_realloc()` | Allocate or resize a buffer, raising `biomc2_error()` on failure. |
| `biomc2_fopen()` | Open an input/output stream through the active execution's path and ownership layer. |
| `biomc2_error()` | Forward a variadic error to the nonreturning internal recovery helper. |
| `biomc2_raise()` | Format a diagnostic and raise an explicit checked upstream status at the execution boundary. |
| `compare_int()` | Compare integer values in ascending order for `qsort()`. |
| `compare_double()` | Historical pointer-order comparator, unused by the current workflows. |
| `biomc2_getline()` | Grow the caller's buffer while reading through newline, then NUL-terminate. Return the character count or `-1` on EOF/read failure. |

### `biomc2_rng.c`

Each allocated handle contains one Curupixa `crpx_rng_stream`. Uniform floating draws and unbiased bounded integers advance this owned state. Seeding is explicit when reproducibility is required. [Random stream methods](methods.md#metropolis-updates) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/biomc2_rng.c)

| Function | Operation and contract |
| --- | --- |
| `new_biomc2_rng()` | Allocate and initialise one stream. |
| `del_biomc2_rng()` | Clear the matching thread-local binding and free the stream. |
| `biomc2_rng_seed()` | Initialise a deterministic stream from a seed and stream identifier. |
| `biomc2_rng_update()` | Initialise the stream according to the active execution's seed policy. |
| `biomc2_rng_uniform()` | Draw a double in $[0,1)$. |
| `biomc2_rng_uniform_pos()` | Reject zero to draw a double in $(0,1)$. |
| `biomc2_rng_uniform_int()` | Use Curupixa's checked rejection sampler for an integer in $[0,n)$. A zero bound is an error. |

### `hashtable.c`

The table owns copied string keys through Curupixa and stores encoded integer values. Insertion preserves the first value for an existing key. An absent label is an ordinary parser lookup outcome, so a probe preserves the prior Curupixa diagnostic handler and error status. [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/hashtable.c)

| Function | Operation and contract |
| --- | --- |
| `new_hashtable()` | Validate the capacity and allocate a Curupixa table, registering its destructor. |
| `del_hashtable()`, `free_curupixa_hashtable()` | Release a table explicitly, or through the recovery ledger. |
| `get_hashtable_value()` | Perform a checked string lookup while suppressing a normal NOT_FOUND diagnostic. |
| `insert_hashtable()` | Insert a new string/integer pair and retain an existing key's first value. |
| `lookup_hashtable()` | Decode a stored integer, returning `-2` when the key is absent. Other checked failures raise recovery. |
| `binary_search_next_available()` | Find the first unfilled slot in a vector with a filled prefix and empty suffix. A full vector is an error. |

### `empirical_frequency.c`

Histogram construction delegates weighted aggregation and ordering to Curupixa, then converts the result to the existing integer compatibility representation. Zero weights contribute nothing. Negative weights, empty effective samples and counts beyond `INT_MAX` are diagnosed. [Weighted summaries](methods.md#weighted-posterior-summaries) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/empirical_frequency.c)

| Function | Operation and contract |
| --- | --- |
| `new_empfreq()`, `del_empfreq()` | Allocate and release a histogram with a specified number of value/frequency entries. |
| `new_empfreq_from_int_weighted()` | Aggregate repeated integers with optional per-observation counts, retain minimum/maximum values and rank by frequency. |
| `new_empfreq_from_int()` | Construct the same histogram with unit observation weights. |
| `find_mode_int_weighted()`, `find_mode_int()` | Return the most frequent value. Equal maximum frequencies resolve to the smallest value. |
| `compare_empfreq_element_decreasing()` | Compare descending frequencies, then ascending values to make modal ties deterministic. |
| `compare_empfreq_element_increasing()` | Compare ascending frequencies. |
| `sort_empfreq_decreasing()`, `sort_empfreq_increasing()` | Sort the compatibility entries using the corresponding comparator. |
| `free_curupixa_empfreq()` | Destroy a temporary upstream histogram through the execution ledger. |

## Bitsets, topology and proposal structure

### `bipartition.c`

A `bipartition` owns its word array and retains a shared `bipsize`. The implementation allocates `size/64+1` words, including a masked trailing word. Resizing changes the active bit count within existing capacity. Most helpers require matching dimensions and valid bit indices. [Tree distances](methods.md#tree-distances) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/bipartition.c)

| Function | Operation and contract |
| --- | --- |
| `new_bipsize()`, `del_bipsize()` | Construct or release reference-counted bit dimensions and the mask of valid trailing bits. |
| `new_bipartition()` | Construct a zeroed vector with newly owned dimensions. |
| `new_bipartition_from_bipsize()` | Construct a zeroed vector retaining existing dimensions. |
| `del_bipartition()` | Decrement its reference count and release words and dimension ownership at zero. |
| `bipsize_resize()` | Change active dimensions and recompute the trailing mask without reallocating vector storage. |
| `bipartition_initialize()` | Clear a vector and set one taxon bit. |
| `bipartition_set_lowlevel()`, `bipartition_unset_lowlevel()` | Change a supplied word/bit position and maintain the one-bit count. |
| `bipartition_copy()` | Copy active words and the stored one-bit count into compatible destination storage. |
| `bipartition_OR()` | Form a union and mask the trailing word. Recount when requested, or add counts for disjoint clades. |
| `bipartition_XOR()` | Form a symmetric difference. Recount when requested, otherwise leave the count as a temporary zero. |
| `bipartition_NOT()` | Form a masked complement and derive its cardinality. |
| `bipartition_count_n_ones()` | Recompute cardinality using population count or the portable clear-lowest-bit loop. |
| `bipartition_is_equal()` | Compare dimensions, cardinalities and active words, masking trailing bits before equality. |
| `bipartition_is_larger()` | Order by cardinality and then by the most significant differing word. |
| `bipartition_flip_to_smaller_set()` | Canonicalise a split by cardinality, choosing the side containing taxon zero on equal-size ties. |
| `bipartition_is_bit_set()`, `bipartition_contains_bits()` | Test a taxon bit or containment of all bits of another split. |
| `bipartition_to_int_vector()` | Write set-bit taxon indices into a caller-supplied bounded vector. |
| `bipartition_replace_bit_in_vector()` | Copy or move a taxon bit across each vector entry, maintaining counts during active-dimension reduction. |
| `bipartition_resize_vector()` | Mask each vector's final active word and recompute its cardinality. |

### `topology.c`

Topology storage contains $n$ leaf nodes and $n-2$ internal nodes. The first leaf represents the root of an unrooted tree. Copies preserve allocated node identities by translating pointers through node IDs. Serialisers return owned Newick buffers. [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/topology.c)

| Function | Operation and contract |
| --- | --- |
| `new_topology()`, `del_topology()` | Allocate or release topology nodes, their split vectors and traversal/mapping storage. |
| `copy_topology_from_nexus_tree()` | Copy parsed connectivity into the working leaf-root representation. |
| `copy_topology_from_topology()` | Copy node connectivity, validity flags and topology score fields into existing storage. |
| `copy_topology_from_topology_mapping()` | Copy a topology while deriving the clade permutation required for likelihood-buffer reuse. |
| `update_topology_sisters()` | Restore each node's sister pointer from parent-child connectivity. |
| `node1_is_child_of_node2()` | Follow parent links to test ancestry, including the equal-node case. |
| `reroot_topology()` | Reverse the parent path to a supplied leaf and make it the working root. An internal requested root is an error. |
| `write_subtree()` | Recursively append one subtree, returning the next output position. |
| `write_tree()` | Allocate and render the complete leaf-root tree using optional labels and display lengths. |
| `topology_to_string()` | Render numeric tip IDs. |
| `topology_to_string_with_name()` | Render caller-supplied taxon labels. |
| `topology_to_string_with_name_generate_length()` | Render labels with independently generated display branch lengths using the supplied length parameters. |

### `curupixa_bridge.c`

The bridge owns stable ID maps, adjacency scratch and a canonical upstream tree. The observed outgroup is a leaf adjacent to a degree-three internal root, representing exactly $2n-3$ integrated edges. The mapping preserves sampler node identities across staged edits and exports.

| Function | Operation and contract |
| --- | --- |
| `free_bridge_tree()`, `free_bridge_owner()`, `bridge_status()` | Register partial-tree or completed bridge destruction and propagate checked upstream errors. |
| `bridge_add_subtree()` | Build the initial canonical representation and record both ID directions. Leaf labels encode immutable sampler taxon IDs. |
| `biomc2_tree_bridge_new()`, `biomc2_tree_bridge_free()` | Own the canonical tree, ID maps and adjacency scratch. |
| `biomc2_tree_bridge_stage()` | Assemble proposed ordered adjacency by canonical ID and validate/apply it through the active edit. |
| `bridge_export_subtree()` | Traverse away from the outgroup and restore the sampler's binary pointers using stable IDs. |
| `biomc2_tree_bridge_export()` | Restore the sampler's leaf-root convention and refresh sister links after a canonical edit. |

### `topology_distance.c`

A comparison borrows packed clades in the sampler's shared taxon order. Curupixa owns RF, historical Hdist and greedy dSPR calculations and optional original-taxon pruning traces. `split_space` retains the upstream workspace, packed-row pointers and optional leaf-report flags. Full RF remains the split symmetric difference and the distance experiment retains its half-RF column. [Tree distances](methods.md#tree-distances)

| Function | Operation and contract |
| --- | --- |
| `tree_metric_name()`, `parse_tree_metric()` | Convert valid metric names and reject unknown input. |
| `new_split_space()`, `del_split_space()`, `free_distance_workspace()` | Own and release the upstream comparison workspace and local adapter arrays. |
| `setup_split_store_recomb_info()`, `setup_split_dont_store_recomb_info()` | Select original-taxon trace recording and maintain the legacy leaf-report flags. |
| `update_clade()`, `create_topology_bipartition_l()` | Compute the current descendant clades. |
| `order_topology_by_bipartition()` | Canonicalise child order using the represented clades. |
| `euler_semitour_mapping()` | Emit the historical shape/leaf traversal encoding. |
| `collect_split_rows()` | Borrow nontrivial packed clades in the shared bit order, excluding the outgroup edge. |
| `compare_topologies()` | Validate taxon dimensions and call the selected upstream packed comparison. |
| `dSPR_is_zero_l()` | Test equality through exact RF. |
| `dSPR_topology_l()` | Select equality/binary, RF, Hdist or cutoff dSPR and translate recorded original indices into leaf flags. |
| `compare_clades()` | Order nodes by their clade bitsets. |
| `mark_lower()`, `mark_upper()` | Maintain compatibility validity selectors during node remapping. |
| `update_topology_from_topology_split()` | Build the node permutation used by existing topology-block bookkeeping. |

### `spr.c`

Proposal kernels mutate a topology in place and retain undo prune/regraft pointers. Their `not_phylo`/`done` flag controls whether partial-likelihood validity flags are invalidated. Per-call candidate lists preserve independent proposal execution. The exact candidate selection determines the proposal probabilities in the sampler. Candidate draws retain their earlier law. Curupixa applies the selected structural move and supplies its inverse without replacing the application's proposal ratios. [Metropolis updates](methods.md#metropolis-updates) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/spr.c)

| Function | Operation and contract |
| --- | --- |
| `spr_apply_random_move_spr()` | Sample a prune edge and a legal non-neighbour regraft edge, then apply one unrooted SPR. |
| `spr_apply_random_move_nni()` | Sample a prune edge and a nearby regraft edge corresponding to NNI. |
| `spr_apply_random_move_internal()` | Restrict the sampled prune node to internal nodes when the taxon count permits. |
| `spr_draw_prune_node()` | Sample an eligible non-root node, with a special quartet case. |
| `spr_draw_prune_internal_node()` | Sample an internal node, falling back to the quartet rule for four taxa. |
| `spr_draw_regraft_node_spr()` | Exclude the prune edge and its neighbours, enumerate remaining edges in caller-provided storage, then sample uniformly. |
| `spr_draw_regraft_node_nni()` | Enumerate and sample eligible edges at graph distance two using a bounded local array. |
| `spr_apply_move_at_nodes()` | Stage the canonical tree, apply the already selected unrooted SPR through Curupixa, export the result and retain its inverse descriptor. |
| `proposal_status()`, `free_proposal_owner()` | Propagate checked proposal statuses and release workspace, edit and bridge in dependency order. |
| `apply_curupixa_move()` | Apply the selected unrooted operation through a staged canonical edit and record inverse IDs plus the auxiliary Hastings factor. |
| `biomc2_proposal_state_free()` | Release the lazy canonical proposal bridge, edit handle and proposal workspace. |
| `undo_udone()` | Clear upper-message validity recursively below an internal node. |
| `spr_apply_multiple_moves()` | Apply a bounded sequence of SPR proposals while rejecting repeated prune/regraft choices. Return `false` when retries exceed the historical limit. |
| `spr_apply_multiple_moves_eulertour()` | Generate repeated SPR moves with sampled traversal encodings to detect returns to earlier tree shapes. Return `false` when the retry rule fails. |

### `linked_topol.c`

The linked topology pool has capacity proportional to $S$ plus fixed backups. Each record covers a contiguous segment interval, and the available-record list supplies temporary proposal nodes. Proposal/accept/reject operations must be paired. They exchange message pointers and topology records without duplicating segment observations. [Cached likelihoods](methods.md#pruning-scaling-and-cached-likelihoods) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/linked_topol.c)

| Function | Operation and contract |
| --- | --- |
| `new_linked_topol()`, `del_linked_topol()` | Allocate and release the topology pool, backup records and chain-owned proposal selector. |
| `insert_topology_left()`, `insert_topology_right()` | Take a record from the available list and splice it beside the supplied active record. |
| `remove_topology()` | Unlink an active record, repair list endpoints and return it to the available list. |
| `pre_add_remove_topology()` | Save a topology backup and bind current likelihood pointers to the accepted state before a compound proposal. |
| `shuffle_topology()` | Generate a nearby backup topology and remap working likelihood ownership to its clades. |
| `add_topology_forward()`, `add_topology_backward()` | Split an interval at a sampled segment boundary and propose a changed left/right topology with the selected kernel. |
| `accept_add_topology_forward()`, `accept_add_topology_backward()` | Commit the new interval's messages and recompute the retained block score. |
| `reject_add_topology_forward()`, `reject_add_topology_backward()` | Restore the original interval endpoints and recycle the proposed record. |
| `remove_topology_forward()`, `remove_topology_backward()` | Copy the preceding/following topology into the candidate block while remapping its messages. |
| `accept_remove_topology_forward()`, `accept_remove_topology_backward()` | Commit remapped messages, merge the adjacent intervals and recycle the redundant record. |
| `reject_remove_topology_forward()`, `reject_remove_topology_backward()` | Restore the saved topology and reverse the likelihood permutation. |
| `shift_topology_forward()`, `shift_topology_backward()` | Insert a temporary subinterval and copy the neighbouring topology across a sampled boundary. |
| `accept_shift_topology_forward()`, `accept_shift_topology_backward()` | Commit the reassigned subinterval and merge it into the neighbouring topology block. |
| `reject_shift_topology_forward()`, `reject_shift_topology_backward()` | Undo the message permutation, restore the original endpoint and recycle the temporary record. |
| `swap_likelihood()`, `unswap_likelihood()` | Apply or reverse an internal-node permutation to the segment message-pointer arrays. |
| `link_current_to_accepted()` | Reset current pointers and scores to the accepted state over the block's segment interval. |
| `link_accepted_to_current()` | Commit current pointers and scores as the accepted state over that interval. |
| `sum_segment_likelihood()` | Sum accepted segment scores into the block's current score. |
| `clear_topology()` | Mark all internal upper and lower messages as valid after consistency has been restored. |

## NEXUS input and parsed trees

### `nexus.c`

These helpers mutate the parser's current line buffer. The comment reader can consume further lines to balance brackets. Case conversion and space removal operate on writable NUL-terminated strings. The input conventions are the historical NEXUS subset documented in the user guide. [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/nexus.c)

| Function | Operation and contract |
| --- | --- |
| `remove_nexus_comments()` | Balance nested comments across lines and remove a complete same-line bracketed comment. Unexpected EOF raises an error. |
| `count_nested_nexus_comments()` | Count opening brackets minus closing brackets in one string. |
| `remove_oneline_nexus_comments()` | Locate a balanced bracketed comment and close its gap in the buffer. Return `NULL` when the comment consumes the line tail. |
| `lowercase_string()`, `uppercase_string()` | Convert characters in place and return the input pointer. |
| `remove_space_from_string()` | Remove whitespace and `>` characters in place, returning the same buffer. |

### `nexus_alignment.c`

Curupixa parses alignment data and owns exact pattern compression. The adapter retains the upstream alignment and copies the labels/sequences needed by existing chain interfaces. It requests contiguous CHARSET metadata and historical missing/gap compatibility. Half-open upstream intervals are converted to the earlier inclusive endpoint convention, preserving the documented boundary offset. [Partition coordinates](partition-candidates.md)

| Function | Operation and contract |
| --- | --- |
| `free_upstream_alignment()` | Adapt upstream destruction to the recovery ledger. |
| `read_alignment_text()` | Read through the directory-aware stream layer, convert carriage returns and reject embedded NUL bytes. |
| `parse_alignment()` | Select explicit compatibility flags and report a final parser failure while preserving the host's diagnostic handler. |
| `read_nexus_alignment_file()` | Validate dimensions, retain parsed patterns, copy labels/sequences and convert/sort legacy CHARSET endpoints. |
| `del_nexus_alignment()` | Release copied sequence buffers, maps, partition endpoints and upstream alignment. Label ownership still transfers to the chain. |
| `print_nexus_alignment()` | Print diagnostic FASTA records wrapped at 80 characters. |

### `nexus_tree.c`

A treespace owns its array of parsed trees and the shared taxon labels used by all its leaves. The reader requires a NEXUS header and a nonempty, completed TREES block. It reads complete semicolon-delimited commands across line breaks, treats nested comments as whitespace, and checks translation-table ordering and bijective taxon mappings before indexing node arrays. Parsed binary trees have $2n-2$ working nodes after suppressing the artificial root. ID remapping aligns leaf zero with the root used by the numerical topology representation. [Data and state](methods.md#data-and-state) [NEXUS reference](references.md#input-representations) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/nexus_tree.c)

| Function | Operation and contract |
| --- | --- |
| `read_nexus_treespace_file()` | Read a NEXUS TREES block, optional TRANSLATE tokens and tree declarations into one owned collection. |
| `nexus_tree_character()` | Read a character while replacing complete nested comments with whitespace and rejecting unbalanced delimiters. The stream cursor is the only mutable reader state. |
| `read_nexus_tree_header()` | Consume the required case-insensitive `#NEXUS` header after leading whitespace or comments, rejecting empty and malformed input. |
| `read_nexus_tree_command()` | Grow a reusable buffer to read one complete semicolon-delimited command across lines. Reject nonempty command text that reaches EOF before its terminator. |
| `nexus_tree_keyword()` | Match a complete case-insensitive command keyword and optionally return its remaining suffix. |
| `new_nexus_treespace()`, `del_nexus_treespace()` | Allocate an empty collection or release its trees, shared names, index and pointer array. |
| `new_nexus_tree()`, `del_nexus_tree()` | Allocate or release tree nodes and node/leaf pointer arrays. Per-leaf shared names are owned by the treespace. |
| `add_tree_to_nexus_treespace()` | Parse a copied Newick string, resolve label tokens against the collection, assign IDs and append the tree. Inconsistent taxon sets raise an error. |
| `translate_taxa_nexus_treespace()` | Read and stage bounded numeric-token/name pairs, require unique IDs covering `1...NTAX` and unique labels, then construct the ordered label index. |
| `average_rate_nexus_tree()` | Return the mean positive stored edge length, or `-1` if no positive length is present. |
| `map_hashtable_order()` | Fill a caller-owned label-to-ID permutation. A missing label raises an error. |
| `order_nexus_treespace_id()` | Apply that leaf permutation to every parsed tree and reroot at the leaf mapped to zero. |
| `new_nexus_tree_from_string()` | Remove spacing, count/resolve the permitted root trifurcation, build nodes recursively and convert to a leaf-root representation. |
| `subtree_nexus_tree()` | Parse one parenthetical substring into an existing node slot, recursively creating children and reading labels/lengths. |
| `read_taxlabel()` | Copy the tip token up to a delimiter or branch-length separator into owned storage. |
| `create_leaflist_nexus_tree()` | Traverse the parsed tree and fill the leaf-pointer vector. |
| `create_node_id_nexus_tree()` | Assign internal IDs recursively after leaf IDs have been fixed. |
| `read_branch_length()` | Search a validated subtree's bounded suffix for its branch length, return zero when absent, and replace negative lengths with zero. Mixed present/absent suffixes are supported. |
| `find_branch_split_newick()` | Find the comma separating the two immediate child substrings using parenthesis depth. |
| `number_of_leaves_in_newick()` | Count leaves and normalise the supported outer trifurcation to the parser's binary form. |
| `validate_newick_subtree()` | Recursively validate nonempty leaf labels, finite numeric lengths and binary internal grammar, allowing a root trifurcation. Return the leaf count before indexed node construction. |
| `unroot_nexus_tree()` | Suppress the old artificial root and attach the parsed representation to a chosen leaf. |
| `reroot_nexus_tree()` | Reroot an existing parsed tree at a supplied leaf while preserving its IDs and branch information. |
| `nexus_tree_to_string()` | Allocate a Newick representation, including branch lengths when present. |
| `nexus_subtree_to_string()` | Append a subtree into the caller-supplied string during serialisation. |
| `graphviz_file_nexus_tree()` | Write the parsed node connectivity as a Graphviz description for inspection. |

## Segment likelihood and chain construction

### `phylogeny.c`

One `phylogeny` owns segment weights, tip indicators, compatibility message selectors and an opaque upstream session. Shared equilibrium frequencies are borrowed from the chain. Numerical internal partials and accepted/trial banks belong to Curupixa. [Pruning and scaling](methods.md#pruning-scaling-and-cached-likelihoods) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/phylogeny.c)

| Function | Operation and contract |
| --- | --- |
| `new_phylogeny()` | Allocate segment state, tip indicators and compatibility selectors. Numerical session construction is lazy. |
| `new_node_likelihood()` | Allocate compatibility selector objects and optional tip buffers. Internal-node selectors have zero numerical patterns. |
| `del_phylogeny()` | Release the upstream session, compatibility selectors, tip buffers, pattern weights and segment storage. |
| `new_phylogeny_from_nexus()` | Construct a segment and initialise its weights and selected alignment-pattern tip messages. |
| `store_likelihood_at_leaf()` | Map DNA/IUPAC/gap symbols to four-state indicators and initialise the scale value to zero. |
| `average_rate_distance_method()` | Estimate a starting mean length from weighted pairwise sequence differences and the historical taxon-scaled Jukes–Cantor correction. |
| `update_equilibrium_frequencies()` | Accumulate weighted allowed-state counts into the caller's frequency vector. Normalisation is done by chain construction. |

### `likelihood.c`

Each segment lazily owns a canonical tree bridge, immutable pattern data, enabled edit handle and incremental Curupixa likelihood session. Numerical pruning and transition kernels live upstream. The adapter keeps the historical scalar accepted/current/proposal scores independent of the numerical session's latest tree baseline. [Likelihood methods](methods.md#pruning-scaling-and-cached-likelihoods)

| Function | Operation and contract |
| --- | --- |
| `likelihood_status()` | Raise a checked upstream status through the execution boundary. |
| `free_likelihood_model()` | Adapt temporary model destruction to call-owned tracking. |
| `free_likelihood_owner()` | Release session, edit, data and bridge in dependency order during checked recovery. |
| `likelihood_model()`, `release_likelihood_model()` | Construct and release an immutable HKY model for the explicitly staged kappa. |
| `update_Q_eigenvalues()` | Stage proposed kappa independently of the segment's accepted value. |
| `update_Q_matrix()` | Stage proposed rate and obtain the upstream exponential-averaged transition matrix. |
| `initialize_likelihood_state()` | Copy all represented tip masks and integer multiplicities, preserving invariant and singleton observations, and construct the session. |
| `biomc2_likelihood_state_free()` | Destroy session, edit, data and bridge in ownership order. |
| `evaluate_segment()` | Reject any pending numerical trial, stage the actual tree relationships, and evaluate under the current proposed HKY parameters. |
| `ln_likelihood()`, `ln_likelihood_moved_branches()` | Evaluate and sum the segments covered by a topology block through the same checked path. |
| `ln_likelihood_proposal()` | Evaluate one segment's parameter or topology trial. |
| `commit_segment()` | Commit numerical state and its associated tree edit. |
| `accept_likelihood()`, `accept_likelihood_moved_branches()` | Commit the covered sessions and copy proposed scores to the sampler's current state. |
| `accept_likelihood_proposal()` | Commit one segment and update its accepted/current scalar scores. |

### `sampler_config.c`

One typed configuration owns its input-path strings and stores the model controls read by both chains. A shared option schema specifies each name, value count, destination field and validation kind for command-line, YAML and historical control inputs. The loader first records explicit command options, then applies defaults, the optional file and the last explicit value for each option. This makes command options override file settings regardless of their argument position. YAML parsing uses libyaml with its document/parser state registered in the execution resource ledger. Invalid input raises the checked workflow's parse, overflow, allocation or I/O status. [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/sampler_config.c)

| Function | Operation and contract |
| --- | --- |
| `biomc2_config_load()` | Construct an owned typed configuration from defaults, an optional input file and explicit command options. Require tree/alignment paths for execution and permit dry configuration printing without them. |
| `biomc2_config_free()` | Release the path strings and configuration after the workflow or dry action finishes. |
| `biomc2_config_print()` | Export the resolved settings as a flat YAML configuration for inspection and reuse. |
| `biomc2_config_help()` | Render the sampler usage, supported long options and their required argument forms. |
| `key_is()` | Match a bounded option token case-insensitively against a complete schema name. |
| `find_option()` | Locate an option schema, including the historical `anneal` alias, or return `-1` when absent. |
| `set_option()` | Convert and validate the schema's values, copy owned paths and replace the typed destination fields. |
| `strip_legacy_comments()` | Compact a line in place while tracking nested bracket comments across lines. Preserve brackets inside single/double quoted tokens and their escaped quotes/backslashes. Time is linear in the line length. |
| `read_quoted_legacy_path()` | Decode a quoted path in place, unescaping its enclosing quote and backslash while preserving other backslashes. Reject an unterminated quote or non-whitespace after the closing quote. Return a borrowed pointer into the line buffer. |
| `read_legacy_config()` | Parse bracket-commented `name=value` controls with exact value counts and optional single/double quoted paths. Reject unclosed bracket comments at EOF. Repeated known keys retain their last value, and unknown legacy names remain inert. |
| `free_yaml_reader()` | Release the active YAML document, parser storage and reader, including during error recovery. |
| `yaml_scalar()` | Borrow a scalar node's text while rejecting non-scalars, embedded NULs and null values. |
| `load_yaml_document()` | Load one document and convert libyaml parser failures to checked allocation, I/O or line-specific parse diagnostics. |
| `read_yaml_config()` | Validate a single mapping document, reject unknown/duplicate keys, and apply scalar or fixed-width sequence values through the shared schema. |
| `read_config()` | Open the supplied path, choose YAML for a `.yaml`/`.yml` extension or the historical reader otherwise, and close the stream. |
| `normalize_config()` | Apply data-independent historical bounds on iteration counts, temperatures and proposal controls. Preserve automatic segment/distance sentinels and diagnose unsupported arithmetic ranges. |
| `print_yaml_path()` | Quote and escape an owned path for YAML output, preserving punctuation, spaces and control characters. |

### `chain_data.c`

A chain owns its substitution parameters, segment array, topology pool, split workspace, boundary arrays, priors and parser-transferred labels. Initialisation uses validated alignment/tree dimensions and maps both inputs to one label order. It also selects the data or prior-only likelihood callbacks. [Data and state](methods.md#data-and-state) [Boundary hierarchy](methods.md#boundary-distance-factors-and-hierarchy) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/chain_data.c)

| Function | Operation and contract |
| --- | --- |
| `new_chain_data_from_file()` | Load a control file through the shared configuration layer, construct the chain and free the temporary configuration. |
| `new_chain_data_from_config()` | Copy typed model controls, read tree/alignment inputs, validate/map taxa, resolve data-dependent segmentation/distance bounds and evaluate initial segment likelihoods. |
| `del_chain_data()` | Release chain-owned labels, segments, topology pool, boundary/prior arrays and cached factorials. |
| `initialize_breakpoint_chain_data()` | Build $S-1$ candidate positions from CHARSET boundaries or a regular alignment partition. |
| `initialize_segment_chain_data()` | Map tree IDs, compress patterns, construct segment messages and choose an initial topology and mean-rate estimate. |
| `initialize_segment_equilibrium_frequencies()` | Pool/normalise state counts, initialise upstream HKY transitions and shared exponential-prior means. |
| `initialize_poisson_chain_data()` | Allocate current/proposal finite normalisers and log-factorial tables, and initialise distance/penalty values from gamma means. |
| `store_chain_data_site_pattern()` | Compact identical alignment columns and retain the original-position to compact-pattern map. |
| `initialize_phylogeny_idx_fixed_size()` | Count compact pattern occurrences inside one segment and fill its active-pattern index list. |
| `ln_likelihood_moved_branches_nodata()`, `ln_likelihood_proposal_nodata()` | Supply the prior-only no-data callbacks used in place of likelihood recalculation. |
| `acceptance_probability_bayesian()` | Accept when a log uniform is below the supplied log target plus proposal ratio. |
| `acceptance_probability_annealing()` | Retain the alternative historical annealing acceptance expression. The standard sampler selects the Bayesian callback. |
| `setup_acceptance_names()` | Supply the labels used for proposal/acceptance counters in progress reporting. |

## Sampling transitions and diagnostics

### `update_chain_params.c`

Continuous proposals operate on one chain and its accepted/proposed segment scores. A successful update commits the new value and affected cached normaliser or transition matrix. Rejection restores transition parameters when they were changed. [Metropolis updates](methods.md#metropolis-updates) [Boundary hierarchy](methods.md#boundary-distance-factors-and-hierarchy) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/update_chain_params.c)

| Function | Operation and contract |
| --- | --- |
| `full_likelihood()` | Compute the historical combined scalar score used in chain swapping and the trace. The methods guide records its hierarchy-audit limitation. |
| `lnTruncate()` | Sum powered Poisson masses over distances zero through `max_distance` and return the log finite normaliser. |
| `calculate_moments()` | Compute the historical first/central-second-moment accumulations from the stored boundary factor. This helper is separate from sampling acceptance. |
| `propose_swap_chains()` | Propose exchanging inverse-temperature labels using the two combined scalar scores and update swap counters. |
| `update_variable_logscale()` | Add a bounded symmetric perturbation to a supplied value. |
| `update_variable()` | Multiply a positive value by an exponential of a bounded symmetric perturbation. |
| `proposal_update_lambda()` | Propose a boundary distance parameter, recalculate its normaliser and include gamma/prior/proposal factors in acceptance. |
| `proposal_update_penalty()` | Propose a boundary penalty and update its powered-distance normaliser and gamma-prior ratio. |
| `proposal_update_substitution_rate()` | Propose a segment mean branch length, score its new transitions and include the exponential-prior and multiplicative-proposal ratios. |
| `proposal_update_substitution_kappa()` | Propose a segment transition/transversion parameter and update eigenvalues, transitions and likelihood before acceptance. |
| `proposal_update_prior_rate()` | Propose the shared mean of the segment-rate exponential priors using their sum and segment count. |
| `proposal_update_prior_kappa()` | Propose the corresponding shared mean for segment $\kappa$ values. |

### `update_chain_topology.c`

These functions combine the in-place topology proposals with distance factors, likelihood differences and Hastings corrections. Every attempted move owns sufficient backup state to restore accepted connectivity/messages when rejected. A distance beyond the configured maximum rejects the move before further scoring. [Metropolis updates](methods.md#metropolis-updates) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/update_chain_topology.c)

| Function | Operation and contract |
| --- | --- |
| `poisson_dist_term()` | Compute the changing distance part of a boundary log-prior ratio at fixed parameters. |
| `poisson_dist_term_awadhi()` | Evaluate that distance contribution at different old/new inverse temperatures for a compound mini-sampler proposal. |
| `poisson_dist_term_no_ratio()` | Compute the distance-dependent boundary term used in an endpoint temperature correction. |
| `mcmc_topol_update()` | Apply a selected NNI/SPR move, evaluate adjacent distances and cached likelihoods, and include the auxiliary Hastings correction for the inner NNI step before accepting or undoing it. |
| `mcmc_topol_update_shuffle()` | Propose several random SPR changes in a backup topology and remap messages before accepting or restoring the original. |
| `mcmc_topol_update_outside()` | Run a within-block heated/cooled mini-sampler with endpoint corrections and commit or restore its accumulated result. |
| `al_awadhi_minisampler()` | Temporarily multiply the chain inverse temperature, run the configured number of topology updates and restore temperature. |
| `proposal_update_topol_birth_forward()`, `proposal_update_topol_birth_backward()` | Split a block to introduce a changed left/right topology and evaluate the compound birth ratio and temporary-temperature corrections. |
| `proposal_update_topol_death_forward()`, `proposal_update_topol_death_backward()` | Remove a block boundary, evaluate the reverse compound proposal and commit or restore the neighbouring topology. |
| `proposal_update_topol_shift_forward()`, `proposal_update_topol_shift_backward()` | Move a topology boundary within neighbouring intervals, including the ratio of eligible boundary-selection counts. |
| `debug_topol()` | Recompute the full likelihood and print node validity/mapping details when its difference exceeds the historical diagnostic threshold. |

### `run_sampler.c`

The driver owns both chain states and their convergence records, and its output handles belong to the first chain's I/O state. The two chains execute serially within a workflow. The file header records the actual stored draw count and selected metric. [Coupled chains and stages](methods.md#coupled-chains-and-stages) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/run_sampler.c)

| Function | Operation and contract |
| --- | --- |
| `run_sampler()` | Retain the filename-based compatibility entry point by loading a shared typed configuration and invoking the configured workflow. |
| `run_sampler_from_config()` | Construct both chains from one immutable configuration, perform warm-up/burn-in/saved sampling, swap temperature labels, report diagnostics and release state. |
| `mcmc_setup_initial_values()` | Calculate initial boundary finite-support log normalisers. |
| `mcmc_set_temperature()` | Set both chains' warm-up inverse temperature according to the logarithmic schedule. |
| `mcmc_forward_backward()` | Run forward/backward boundary scans and optional extra within-block topology updates, cleaning the linked mosaic between stages. |
| `mcmc_forward()`, `mcmc_backward()` | Traverse the active mosaic in the respective direction and select birth, death or shift proposals with boundary-specific corrections. |
| `clean_linked_topology()` | Merge equal adjacent topologies, remap their messages and update total discrepancy and breakpoint counters. |
| `open_output_files()` | Open prior/posterior tree and distance files and write NEXUS labels, dimensions, metric and candidate boundaries. |
| `sample_to_output_file()` | Serialise the current cold chain's topology blocks, combined score, hyperprior means and positive boundary distances. |
| `close_output_files()` | Complete the NEXUS tree block and close both output streams. |
| `print_initial_info()` | Report dimensions, iteration counts, proposal tuning and temperatures. |
| `print_header()` | Render the acceptance-counter column labels. |
| `set_frequency_to_zero()` | Reset all proposal and acceptance counts for a reporting interval. |
| `print_acceptance_rates()` | Print acceptance proportions, move proportions and current discrepancy/breakpoint totals. |
| `estimate_time()` | Convert accumulated CPU clock ticks and a remaining-work factor to a textual duration estimate. |

### `convergence.c`

The convergence object owns snapshots of selected initial topologies and separate return-time accumulators for topologies and boundaries. The sampler updates it during saved sampling scans. `report_convergence()` consumes and releases the record. [Coupled chains and stages](methods.md#coupled-chains-and-stages) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/convergence.c)

| Function | Operation and contract |
| --- | --- |
| `new_convergence()`, `del_convergence()` | Allocate or release reference topologies, segment positions and all SRQ accumulators. |
| `new_srq_plot()` | Allocate a zeroed return-count/moment accumulator. |
| `prepare_convergence()` | Snapshot the current block topologies and end positions as tracked reference events. |
| `update_convergence()` | Advance the counter, test topology/boundary returns and update their SRQ records. |
| `update_srq_status()` | Record a return time and update running interval and regression moments. |
| `calculate_srq_coefficients()` | Derive scaled slope, correlation, interval variability and return frequency when enough visits exist. Otherwise write zero results. |
| `report_convergence()` | Print the tracked diagnostics, including short-run information, and destroy the convergence object. |

## Posterior processing

### `summary.c`

The summary owns compact topology records, per-segment/per-draw index and distance arrays, original-to-compact mappings, draw weights and frequency tables. Its trace readers validate cross-file draw/tree consistency. Compaction keeps original draw multiplicities, so the loss calculations and profiles operate on weighted posterior samples. [Weighted posterior summaries](methods.md#weighted-posterior-summaries) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/summary.c)

| Function | Operation and contract |
| --- | --- |
| `read_summary_from_file()` | Construct a summary, read both traces, compact redundant state and build posterior statistics. |
| `read_summary_topol_from_file()` | Read/align all sampled trees, retain owned label copies and construct the original-to-distinct topology mapping. |
| `read_summary_dist_from_file()` | Read header/boundaries and actual sample rows, map their tree order and reject incomplete or inconsistent traces. Historical headers without a metric imply dSPR. |
| `del_summary()` | Release all owned topologies, tables, coordinate mappings, histograms and split workspace. |
| `remove_duplicate_trees_from_summary()` | Identify equal splitsets, compact retained topology pointers and update every original tree's index. |
| `remove_duplicate_segments_from_summary()` | Remove boundaries with zero distance in all draws and retain their coordinates as coldspots. |
| `remove_duplicate_samples_from_summary()` | Compact draws having the same segment topologies and boundary distances, retaining multiplicity and original-index mapping. |
| `create_bp_location_heap()` | Construct each compact draw's sorted breakpoint positions, with artificial alignment endpoints for location loss. A zero-breakpoint draw has a `NULL` position vector. |
| `create_posterior_recomb_freq()` | Build weighted breakpoint-count/distance histograms and per-boundary event totals. |
| `create_empfreq_tree()` | Build the weighted topology distribution for every retained segment. |
| `new_mosaic()`, `del_mosaic()` | Allocate or release boundary index/quantile arrays and $K+1$ topology distributions for an estimated $K$-breakpoint mosaic. |

### `summary_cluster.c`

Mosaic estimation operates on the compact summary and its weights. The location-loss routines borrow sorted breakpoint arrays whose first/last entries represent the alignment endpoints. The current medoid calculation uses pairwise losses directly, and retains an older explicit matrix helper for inspection. [Weighted posterior summaries](methods.md#weighted-posterior-summaries) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/summary_cluster.c)

| Function | Operation and contract |
| --- | --- |
| `new_distance_matrix()`, `del_distance_matrix()` | Allocate/release a square integer distance matrix and borrow its element-weight vector. |
| `calculate_distance_matrix_bp_loc()` | Fill the historical explicit breakpoint-location matrix and print minimum weighted-loss candidates. |
| `pair_distance_bp_loc()` | Add the directed nearest-breakpoint losses between two draws, treating zero-breakpoint draws through alignment endpoints. |
| `single_distance_bp_loc()` | Sum distances from each breakpoint in one sorted vector to the nearest breakpoint or endpoint of the other. |
| `new_mosaic_from_centroid()` | Select the sampled mosaic minimising weighted pairwise location loss, with a total-tree-distance tie break. Worst-case pair enumeration is quadratic in $J$. |
| `new_mosaic_from_quantile()` | Partition pooled breakpoint mass into the modal number of equal-mass regions, choose central/quantile indices and ensure distinct mosaic boundaries. |
| `create_mosaic_topology_distribution()` | Pool segment topology frequencies within each estimated mosaic interval into owned weighted histograms. |

### `summary_profile.c`

The exporters operate on compact integer draw arrays and their original multiplicities. The all-draw group includes every draw. The modal group conditions on the original sample's modal breakpoint count. Each temporary `posterior_distribution` owns its aggregated histogram and stores its weight, first moment, positive weight, mode and population standard deviation. These summaries describe posterior spread. Temporal Monte Carlo diagnostics require the original chain ordering. [Weighted posterior summaries](methods.md#weighted-posterior-summaries) [Source](https://github.com/leomrtns/recomb-biomc2/blob/main/src/summary_profile.c)

For a sorted integer support with total weight $W$, `posterior_quantile()` returns the smallest support value reaching cumulative rank $\lceil pW\rceil$. The median uses $p=1/2$ and the interval tails use $p=1/40$ and $39/40$. The convention includes zeros and preserves integer support without interpolation. [Hyndman and Fan (1996), empirical inverse CDF](https://doi.org/10.1080/00031305.1996.10473566)

| Function | Operation and contract |
| --- | --- |
| `compare_posterior_value()` | Sort histogram support by its integer value using relational comparisons without subtraction. |
| `compare_profile_boundary()` | Sort active boundaries and zero-event coldspots by alignment coordinate. |
| `make_posterior_distribution()` | Select all/modal compact draws, aggregate nonnegative integer values through Curupixa and calculate weighted totals, mean, population SD and smallest-value modal tie break. `NULL` values represent an all-zero boundary. |
| `posterior_quantile()` | Evaluate an exact rational cumulative rank and return the corresponding inverse-CDF integer quantile. |
| `write_profile_boundary()` | Write legacy counts and derived breakpoint probability, unconditional/conditional distance means and integer quantiles for one boundary/group. The conditional mean is `NA` when positive weight is zero. Release the temporary histogram. |
| `write_breakpoint_profile()` | Export every candidate boundary in coordinate order for both groups, retaining the first eight legacy columns and appending derived posterior values and schema version. |
| `write_posterior_distribution()` | Write the weighted mean, SD, mode, range, quantiles and zero probability to one statistics stream, and complete support counts/probabilities to a distribution stream. |
| `write_posterior_summaries()` | Export `breakpoint_count` and `total_distance` for both groups to `posterior-summary.tsv` and `posterior-distributions.tsv`, with metric, alignment length and schema metadata. |

Histogram preparation uses $O(J\log J)$ time and $O(J)$ scratch per variable. Per-boundary summaries repeat this work for each candidate boundary and sort the boundary list by coordinate. Counts retain compact-draw multiplicities, and the exporter releases its temporary arrays and histograms after each group.
