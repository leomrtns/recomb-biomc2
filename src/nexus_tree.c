/* SPDX-License-Identifier: GPL-2.0-or-later
 * Parse, label and serialise bifurcating NEXUS trees.
 */
/* Copyright (C) 2006  Leonardo de Oliveira Martins
 * 
 * leo at lbm ab a u-tokyo ac jp 
 *
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License
 * as published by the Free Software Foundation; either version 2
 * of the License, or (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program; if not, write to the 
 * Free Software Foundation, Inc., 51 Franklin Street, 
 * Fifth Floor, Boston, MA  02110-1301, USA.
 */

/*! \file nexus_tree.c
 *  \ingroup nexus 
 *  \brief Reads tree files in nexus format.
 */

#include "nexus.h"
#include <errno.h>
#include <limits.h>

#define DEFAULTBLENGTH 0. /*!< \brief Default branch length. */

/* local funtion prototypes */

/*! \brief Allocates memory for nexus_tree_struct. */
nexus_tree new_nexus_tree (int nleaves);

/*! \brief Allocates memory for nexus_treespace_struct (set of trees present in
 * nexus file).  */
nexus_treespace new_nexus_treespace (void);

/*! \brief Frees memory used by tree. */
void del_nexus_tree (nexus_tree T);

/*! \brief Reads tree from file and store in treespace. */
void add_tree_to_nexus_treespace (nexus_treespace tsp, const char *string, bool translate);

/*! \brief Reads translation table (one line) of the form "number = taxa name" in tree file. */
void translate_taxa_nexus_treespace (nexus_treespace tsp, char *string);

/*! \brief Creates nexus_tree structure. 
 *  
 * Given a string with a tree in newick format, initialize the tree and reroot
 * it on an arbitrary leaf (the first appearing on the string).
 * \param[in] string string with tree information in newick format (with or
 * without branch lengths)
 * \return newly created nexus_tree_struct
 */
nexus_tree new_nexus_tree_from_string (char **string);

/*! \brief Recursive function that creates a node based on parenthetic structure. */
nexus_node subtree_nexus_tree (nexus_tree tree, char *lsptr, char *rsptr, int *node_id, nexus_node up);

/*! \brief Reads leaf name (or number, if translation table is present). */
char* read_taxlabel ( const char *name_start, const char *name_end);

/*! \brief Preorder initialization of leaves. */
void create_leaflist_nexus_tree (nexus_tree tree, nexus_node this, int *id);

/*! \brief Remove the original root node (useless) and reroot on an arbitrary leaf. */
nexus_node unroot_nexus_tree (nexus_node oldroot, nexus_node newroot);

/*! \brief Counts the number of leaves and resolves (one) trifurcation of tree string. */
int number_of_leaves_in_newick (char **string);

/*! \brief Preorder initialization of _internal_ nodes; 'id' should be >= nleaves. */
void create_node_id_nexus_tree (nexus_node this, int *id);

/*! \brief Searches for (last reported) branch length on string or return default value.  */
double read_branch_length (const char *left_string_ptr, const char *right_string_ptr);

/*! \brief Returns position of innermost comma (divides string into two subtrees). */
int find_branch_split_newick (char *left_string_ptr, char *right_string_ptr);

/*! \brief Recursive function that prints node info to string in top-bottom order. */
static char *nexus_subtree_to_string (char *str, const nexus_node node, const bool has_branches);

nexus_tree
new_nexus_tree (int nleaves) 
{
	nexus_tree tree;
	int i, sizeof_node = sizeof (struct nexus_node_struct);

	tree = 
	(nexus_tree) biomc2_malloc (sizeof (struct nexus_tree_struct));
	tree->root = (nexus_node) biomc2_malloc (sizeof (struct nexus_node_struct));
	tree->nleaves = nleaves;
	tree->nnodes  = 2*nleaves - 2;
 	tree->has_branches = false;
	
	tree->nodelist =
	(nexus_node*) biomc2_malloc (tree->nnodes * sizeof (nexus_node));
	tree->leaflist =
	(nexus_node*) biomc2_malloc (tree->nleaves * sizeof (nexus_node));
	
  /* tree->nodelist will store the actual nodes */
  for (i=0; i<tree->nnodes; i++) { 
    tree->nodelist[i] = (nexus_node) biomc2_malloc (sizeof_node);
    tree->nodelist[i]->taxlabel = NULL;
  }

  return tree;
}

/*! \brief Read one NEXUS character, treating nested comments as whitespace.
 * An unmatched comment delimiter raises a recoverable parse error. The stream
 * cursor is the only mutable state, so each reader can run independently. */
static int
nexus_tree_character (FILE *stream)
{
  int character = getc (stream);
  if (character == ']') biomc2_error ("unmatched closing NEXUS comment");
  if (character != '[') return character;
  size_t depth = 1;
  while (depth) {
    character = getc (stream);
    if (character == EOF) biomc2_error ("unterminated NEXUS comment");
    if (character == '[') depth++;
    if (character == ']') depth--;
  }
  return ' ';
}

/*! \brief Consume the required #NEXUS header before reading tree commands.
 * Leading whitespace and comments are accepted. Empty or comment-only input
 * fails before any tree-space pointers are accessed. */
static void
read_nexus_tree_header (FILE *stream)
{
  int character;
  do character = nexus_tree_character (stream); while (character != EOF && isspace (character));
  const char *header = "#NEXUS";
  for (size_t i = 0; header[i]; i++) {
    if (character == EOF || toupper (character) != header[i])
      biomc2_error ("not a NEXUS tree file: expected #NEXUS header");
    character = nexus_tree_character (stream);
  }
  if (character != EOF && !isspace (character))
    biomc2_error ("invalid #NEXUS header");
}

/*! \brief Read a complete semicolon-delimited command without comments.
 * Commands may span lines. The reusable buffer is call-owned and all reads are
 * bounded by its capacity. A nonempty command ending at EOF is malformed. */
static bool
read_nexus_tree_command (FILE *stream, char **buffer, size_t *capacity)
{
  size_t length = 0;
  int character;
  while ((character = nexus_tree_character (stream)) != EOF) {
    if (!length && isspace (character)) continue;
    if (character == ';') {
      if (!length) continue;
      (*buffer)[length] = '\0';
      return true;
    }
    if (length + 1 >= *capacity) {
      if (*capacity > SIZE_MAX / 2) biomc2_error ("NEXUS command is too long");
      *capacity = *capacity ? *capacity * 2 : 256;
      *buffer = biomc2_realloc (*buffer, *capacity);
    }
    (*buffer)[length++] = (char)character;
  }
  if (ferror (stream)) biomc2_error ("could not read NEXUS tree stream");
  if (length) biomc2_error ("unterminated NEXUS tree command");
  return false;
}

/*! \brief Match a complete, case-insensitive command keyword and its suffix. */
static bool
nexus_tree_keyword (const char *command, const char *keyword, const char **suffix)
{
  while (isspace ((unsigned char)*command)) command++;
  size_t length = strlen (keyword);
  if (strncasecmp (command, keyword, length) ||
      (command[length] && !isspace ((unsigned char)command[length]))) return false;
  if (suffix) *suffix = command + length;
  return true;
}

/*! \brief Read a nonempty NEXUS TREES block with checked command ordering.
 * TREE and TRANSLATE commands require a preceding BEGIN TREES command. Header,
 * comment and block failures are reported at the API recovery boundary rather
 * than returning a NULL or empty tree space to numerical callers.
 * Reference: Maddison et al. (1997), Syst. Biol. 46, 590-621,
 * doi:10.1093/sysbio/46.4.590. */
nexus_treespace
read_nexus_treespace_file (char *seqfilename)
{
  nexus_treespace treespace = NULL;
  FILE *seqfile = biomc2_fopen (seqfilename, "r");
  char *command = NULL;
  size_t capacity = 0;
  bool in_trees = false, translate = false;
  read_nexus_tree_header (seqfile);
  while (read_nexus_tree_command (seqfile, &command, &capacity)) {
    const char *suffix;
    if (nexus_tree_keyword (command, "BEGIN", &suffix)) {
      if (nexus_tree_keyword (suffix, "TREES", NULL)) {
        if (in_trees) biomc2_error ("nested BEGIN TREES block");
        in_trees = true;
        if (!treespace) treespace = new_nexus_treespace ();
      }
      continue;
    }
    if (nexus_tree_keyword (command, "END", NULL) ||
        nexus_tree_keyword (command, "ENDBLOCK", NULL)) {
      in_trees = false;
      continue;
    }
    if (nexus_tree_keyword (command, "TRANSLATE", NULL)) {
      if (!in_trees) biomc2_error ("TRANSLATE requires BEGIN TREES");
      if (treespace->ntrees || translate) biomc2_error ("TRANSLATE must precede all trees and appear once");
      translate_taxa_nexus_treespace (treespace, command);
      translate = true;
    }
    else if (nexus_tree_keyword (command, "TREE", NULL) ||
             nexus_tree_keyword (command, "UTREE", NULL)) {
      if (!in_trees) biomc2_error ("TREE requires BEGIN TREES");
      char *newick = strchr (command, '=');
      if (!newick) biomc2_error ("TREE command is missing '='");
      add_tree_to_nexus_treespace (treespace, newick + 1, translate);
    }
  }
  fclose (seqfile);
  free (command);
  if (!treespace || !treespace->ntrees) biomc2_error ("NEXUS file contains no trees");
  if (in_trees) biomc2_error ("unterminated BEGIN TREES block");
  return treespace;
}

nexus_treespace
new_nexus_treespace (void) 
{
	nexus_treespace tsp;
	
	tsp = (nexus_treespace) biomc2_malloc (sizeof (struct nexus_treespace_struct));

	tsp->ntrees  = 0;
	tsp->nleaves = 0;
	tsp->nnodes  = 0;
  tsp->T = NULL;
  tsp->taxlabel = NULL;
  tsp->taxlabel_hash = NULL;
	/* tsp->T vector is increased by add_tree_to_nexus_treespace() 
	 * tsp->taxlabel vector is setup by translate_taxa_nexus_treespace() or
	 * add_tree_to_nexus_treespace(), whichever is used
	 * tsp->taxlabel_hash is setup by one of the above */
	return tsp;
}

void
del_nexus_treespace (nexus_treespace tsp) 
{
  if (tsp) {
    int i;
		if (tsp->T) {
      for (i=tsp->ntrees-1; i>=0; i--) if (tsp->T[i]) {
        del_nexus_tree (tsp->T[i]);
			}
			free (tsp->T);
		}
		if (tsp->taxlabel) { 
			for (i=tsp->nleaves-1; i>=0; i--) 
				if (tsp->taxlabel[i])  free (tsp->taxlabel[i]);
			free (tsp->taxlabel);
		}
		del_hashtable (tsp->taxlabel_hash);
		free (tsp);
  }
}

void 
del_nexus_tree (nexus_tree T) 
{
	if (T) {
		int i;
		for (i=T->nnodes-1; i >=0; i--) {
			if (T->nodelist[i]) {
				/* taxlabels cannot be freed here since they are shared in treespace 
				 * COMMENT from BUG 2008.08.14: if they are shared (pointers to singly initialized tsp->taxlabel) there is no
				 * need to free them */	
				/*	if (T->nodelist[i]->taxlabel) free (T->nodelist[i]->taxlabel); */
				free (T->nodelist[i]);
			}
		}
		if (T->nodelist) free (T->nodelist);
		if (T->leaflist) free (T->leaflist);
		free (T);
	}
}

/*! \brief Add a tree while enforcing a one-to-one mapping of taxa.
 * Translated leaf tokens must be complete integers in the table's range. Every
 * tree must contain each taxon exactly once, including the first translated
 * tree. This ensures later node-ID indexing is a permutation, in O(leaves) time. */
void
add_tree_to_nexus_treespace (nexus_treespace tsp, const char *string, bool translate)
{
  if (!tsp) biomc2_error ("TREE requires an initialised tree space");
  char *local_string = biomc2_malloc (strlen (string) + 1);
  strcpy (local_string, string);
  nexus_tree tree = new_nexus_tree_from_string (&local_string);
  free (local_string);
  if (!tsp->ntrees && !translate) {
    tsp->nnodes = tree->nnodes;
    tsp->nleaves = tree->nleaves;
    tsp->taxlabel = biomc2_malloc ((size_t)tsp->nleaves * sizeof *tsp->taxlabel);
    tsp->taxlabel_hash = new_hashtable (tsp->nleaves);
    for (int i = 0; i < tsp->nleaves; i++) {
      char *label = tree->leaflist[i]->taxlabel;
      if (lookup_hashtable (tsp->taxlabel_hash, label) >= 0)
        biomc2_error ("duplicate tree taxon '%s'", label);
      tsp->taxlabel[i] = label;
      insert_hashtable (tsp->taxlabel_hash, label, i);
      tree->leaflist[i]->id = i;
    }
  }
  else {
    if (tsp->nleaves != tree->nleaves)
      biomc2_error ("number of leaves disagrees between trees or TRANSLATE table");
    bool *seen = biomc2_malloc ((size_t)tsp->nleaves * sizeof *seen);
    memset (seen, 0, (size_t)tsp->nleaves * sizeof *seen);
    for (int i = 0; i < tree->nleaves; i++) {
      char *label = tree->leaflist[i]->taxlabel;
      int index;
      if (translate) {
        char *end;
        errno = 0;
        long token = strtol (label, &end, 10);
        if (errno || end == label || *end || token < 1 || token > tsp->nleaves)
          biomc2_error ("translated tree taxon '%s' is outside 1...NTAX", label);
        index = (int)token - 1;
      }
      else {
        index = lookup_hashtable (tsp->taxlabel_hash, label);
        if (index < 0) biomc2_error ("leaf names disagree between trees");
      }
      if (seen[index]) biomc2_error ("duplicate taxon in tree");
      seen[index] = true;
      free (label);
      tree->leaflist[i]->taxlabel = tsp->taxlabel[index];
      tree->leaflist[i]->id = index;
    }
    free (seen);
    tsp->nnodes = tree->nnodes;
  }
  int internal_id = tsp->nleaves;
  create_node_id_nexus_tree (tree->root->left, &internal_id);
  tsp->ntrees++;
  tsp->T = biomc2_realloc (tsp->T, (size_t)tsp->ntrees * sizeof *tsp->T);
  tsp->T[tsp->ntrees - 1] = tree;
}

/*! \brief Read a complete NEXUS TRANSLATE command with bounded label parsing.
 * Entries may arrive in any order, but their unique integer IDs must cover
 * 1...NTAX. Stage labels by entry count before indexing IDs, preventing sparse,
 * negative or repeated tokens from accessing outside the allocated table.
 * Time and temporary storage are O(taxa + command length).
 * Reference: Maddison et al. (1997), doi:10.1093/sysbio/46.4.590. */
void
translate_taxa_nexus_treespace (nexus_treespace tsp, char *string)
{
  if (!tsp || tsp->taxlabel) biomc2_error ("invalid TRANSLATE command order");
  const char *suffix;
  if (!nexus_tree_keyword (string, "TRANSLATE", &suffix)) biomc2_error ("expected TRANSLATE command");
  const char *cursor = suffix;
  int *tokens = NULL;
  while (true) {
    while (isspace ((unsigned char)*cursor)) cursor++;
    if (!*cursor) break;
    char *end;
    errno = 0;
    long token = strtol (cursor, &end, 10);
    if (errno || end == cursor || token < 1 || token > INT_MAX || !isspace ((unsigned char)*end))
      biomc2_error ("invalid TRANSLATE taxon token");
    cursor = end;
    while (isspace ((unsigned char)*cursor)) cursor++;
    const char *label_start = cursor;
    while (*cursor && *cursor != ',') cursor++;
    const char *label_end = cursor;
    while (label_end > label_start && isspace ((unsigned char)label_end[-1])) label_end--;
    size_t label_length = (size_t)(label_end - label_start);
    if (!label_length || label_length >= MAX_NAME_LENGTH)
      biomc2_error ("empty or overlong TRANSLATE taxon label");
    for (const char *character = label_start; character < label_end; character++)
      if (isspace ((unsigned char)*character)) biomc2_error ("unexpected whitespace in TRANSLATE label");
    tsp->nleaves++;
    tsp->taxlabel = biomc2_realloc (tsp->taxlabel, (size_t)tsp->nleaves * sizeof *tsp->taxlabel);
    tokens = biomc2_realloc (tokens, (size_t)tsp->nleaves * sizeof *tokens);
    tokens[tsp->nleaves - 1] = (int)token;
    char *label = biomc2_malloc (label_length + 1);
    memcpy (label, label_start, label_length);
    label[label_length] = '\0';
    tsp->taxlabel[tsp->nleaves - 1] = label;
    if (!*cursor) break;
    cursor++;
    const char *next = cursor;
    while (isspace ((unsigned char)*next)) next++;
    if (!*next) biomc2_error ("TRANSLATE ends with an empty entry");
  }
  if (tsp->nleaves < 3) biomc2_error ("TRANSLATE requires at least three taxa");
  char **ordered = biomc2_malloc ((size_t)tsp->nleaves * sizeof *ordered);
  memset (ordered, 0, (size_t)tsp->nleaves * sizeof *ordered);
  tsp->taxlabel_hash = new_hashtable (tsp->nleaves);
  for (int i = 0; i < tsp->nleaves; i++) {
    if (tokens[i] > tsp->nleaves || ordered[tokens[i] - 1])
      biomc2_error ("TRANSLATE tokens must uniquely cover 1...NTAX");
    char *label = tsp->taxlabel[i];
    if (lookup_hashtable (tsp->taxlabel_hash, label) >= 0)
      biomc2_error ("duplicate TRANSLATE taxon label '%s'", label);
    ordered[tokens[i] - 1] = label;
    insert_hashtable (tsp->taxlabel_hash, label, tokens[i] - 1);
  }
  free (tokens);
  free (tsp->taxlabel);
  tsp->taxlabel = ordered;
}

double
average_rate_nexus_tree (nexus_tree T)
{
  int i, j = 0;
  double rate = 0.;

  for (i=0; i< T->nnodes; i++)
    if (T->nodelist[i]->branch_length>0) {
      rate += T->nodelist[i]->branch_length;
      j++;
    }
	if (rate>0)
		return rate/(double)(j);
	else return -1.;
}

void map_hashtable_order (int *order, hashtable hash, char **taxlabel, int size)
{
  int i;

  for (i=0; i < size; i++) {
	order[i] = lookup_hashtable (hash, taxlabel[i]);
	if (order[i] < 0) biomc2_error ( "tree label %s not found in sequence data\n", taxlabel[i]); 
  }
}

void order_nexus_treespace_id (nexus_treespace t, int *order)
{
  int i, j, root_id;

  for (i=0; i < t->ntrees; i++) {
	root_id = -1;
	for (j=0; j < t->nleaves; j++) {
	  t->T[i]->leaflist[j]->id = order[ t->T[i]->leaflist[j]->id ];
	  if (!t->T[i]->leaflist[j]->id) root_id = j;
	}
	if (root_id < 0) biomc2_error ( "problem in alignment X tree mapping\n");
	reroot_nexus_tree (t->T[i], t->T[i]->leaflist[root_id]);
  }
}

nexus_tree
new_nexus_tree_from_string (char **string) 
{
  char *lptr, *rptr;
  int id, nleaves;
	nexus_tree T; 
	
	*string = remove_space_from_string (*string);
	nleaves = number_of_leaves_in_newick (string); /* resolves trifurcation */
  T = new_nexus_tree (nleaves);
  if (strchr (*string, ':')) T->has_branches = true;
	
	/* begin & end of string */
	lptr = *string;	
	rptr = *string + strlen (*string) - 1;
	
	id = -1; /* This function does the actual creation of the tree */
	T->root = subtree_nexus_tree (T, lptr, rptr, &id, NULL);
	
	id = 0; /* vector of pointers to the tree leaves */
	create_leaflist_nexus_tree (T, T->root, &id); 

	/* reroot the tree on a leaf and remove extra (innermost) node */
	T->root = unroot_nexus_tree (T->root, T->leaflist[0]);
	
  return T;
}

nexus_node
subtree_nexus_tree (nexus_tree tree, char *lsptr, char *rsptr, int *node_id, nexus_node up) 
{
	nexus_node thisnode;
  if (lsptr > rsptr || *node_id >= tree->nnodes) biomc2_error ("invalid Newick subtree");
	
	if (*node_id<0) thisnode = tree->root;
	else thisnode = tree->nodelist[*node_id];	
	thisnode->up = up;
	thisnode->id = -1; 
	thisnode->branch_length = tree->has_branches ? read_branch_length (lsptr, rsptr) : DEFAULTBLENGTH;
	thisnode->left = NULL;
	thisnode->right = NULL;
	thisnode->taxlabel = NULL;

	(*node_id)++;

	if (*lsptr == '(') { /* internal node */
		char *newend = rsptr;
		int comma_pos = find_branch_split_newick (lsptr, rsptr);
		
		thisnode->left = subtree_nexus_tree (tree, lsptr+1, lsptr+comma_pos-1, node_id, thisnode);
		
		while (newend != lsptr && newend != NULL && *newend != ')') newend--;
		if (newend == lsptr) newend = rsptr;
		
		thisnode->right = subtree_nexus_tree (tree, lsptr+comma_pos+1, newend-1, node_id, thisnode);
 	}

  else { /* leaf */
		thisnode->taxlabel = read_taxlabel (lsptr, rsptr);
  }
	
  return thisnode;
}

char *
read_taxlabel ( const char *name_start, const char *name_end) 
{
	size_t seqsize;
  size_t i;
	char *tmp, *label=NULL;
  tmp = (char*) name_start;
  while ((tmp <= name_end) && (*tmp != ',') && (*tmp != ')') && (*tmp != ':')) tmp++;
  seqsize = tmp - name_start;
  i = sizeof (char)*(seqsize+1);
  label = (char*) biomc2_malloc (i);
  label[0] = '\0';
//  sprintf (label, '\0');
	strncat (label, name_start, seqsize);
	return label;
}

void
create_leaflist_nexus_tree (nexus_tree tree, nexus_node this, int *id) 
{
	if (this->taxlabel != NULL) {
    if (*id >= tree->nleaves) biomc2_error ("too many Newick leaves");
		tree->leaflist[(*id)++] = this;
  }
	else {
		if (this->left) create_leaflist_nexus_tree (tree, this->left, id);
		if (this->right) create_leaflist_nexus_tree (tree, this->right, id);
	}
}

void
create_node_id_nexus_tree (nexus_node this, int *id) 
{
  this->id = (*id)++;
  if ( (this->left)  && (this->left->id < 0)  ) create_node_id_nexus_tree (this->left, id);
  if ( (this->right) && (this->right->id < 0) ) create_node_id_nexus_tree (this->right, id);
}

/*! \brief Read only the branch-length suffix belonging to this node's slice.
 * A tree may contain a mixture of explicit and default lengths. Stop at a
 * structural delimiter or the start of this slice, avoiding backward scans
 * into preceding leaves when the current node has no length. */
double
read_branch_length (const char *left_string_ptr, const char *right_string_ptr)
{
  const char *cursor = right_string_ptr;
  while (cursor >= left_string_ptr) {
    if (*cursor == ':') {
      double branch = strtod (cursor + 1, NULL);
      return branch < 0. ? 0. : branch;
    }
    if (*cursor == ')' || *cursor == '(' || *cursor == ',') break;
    if (cursor == left_string_ptr) break;
    cursor--;
  }
  return DEFAULTBLENGTH;
}

int
find_branch_split_newick (char *left_string_ptr, char *right_string_ptr) 
{
	int nLevel = 0;
	int comma_position = 0;
	char *treeptr = left_string_ptr;
	
	while ((*treeptr != ',') || (nLevel != 1)) {
		if (*treeptr == '(') nLevel++;
		if (*treeptr == ')') nLevel--;
		treeptr++;
		comma_position++;
    if (treeptr == right_string_ptr) return comma_position; // added 20160809, to avoid complain of unused *right var
	}
	return comma_position;
}

nexus_node
unroot_nexus_tree (nexus_node oldroot, nexus_node newroot) 
{
	if (!newroot->taxlabel)
		biomc2_error ( "cannot root internal node\n");
	else {
		nexus_node pup = newroot->up, p = newroot, tmp;
		double tmpd1 = p->branch_length, tmpd2 = 0.0;
		p->branch_length = 0.0;
		if (pup != oldroot) { /* climbing up the tree */
			newroot->left = pup;  /* we define that root has only left child */
			newroot->up = NULL;
			while (pup->up != oldroot) {
				/* (newroot) ...  p -> pup -> tmp  ... (oldroot) */
				tmp = pup->up;    /*otherwise we loose track of old parent */
				if (pup->left == p)
					pup->left = tmp;
				else
					pup->right = tmp;
				pup->up = p;
				tmpd2 = pup->branch_length;
				pup->branch_length = tmpd1;
				tmpd1 = tmpd2;
				p = pup;
				pup = tmp;
			}                   // while ()
			/* now pup->up points to old root, that will be removed */
			/* p -> pup -> oldroot <- tmp */
			if (pup->up->left == pup)
				tmp = pup->up->right;
			else
				tmp = pup->up->left;
			if (pup->left == p)
				pup->left = tmp;
			else
				pup->right = tmp;
			pup->up = p;
			tmp->up = pup;
			tmp->branch_length += pup->branch_length;
			pup->branch_length = tmpd1;
		} //if (pup != oldroot)
		
		else { /* pup (=newroot->up) == oldroot */
			if (pup->left == p)
				newroot->left = pup->right;
			else
				newroot->left = pup->left;
			newroot->up = NULL;
			newroot->left->up = newroot;
			newroot->left->branch_length += tmpd1;
		}
		free (oldroot);
	} // else() (not internal node)
  return newroot;
}

nexus_node
reroot_nexus_tree (nexus_tree tree, nexus_node newroot) 
{
 	if (!newroot->taxlabel)
 		biomc2_error ( "cannot root internal node\n");
	if (newroot != tree->root) {
		nexus_node pup = newroot->up, p = newroot, tmp = newroot->up->up;
		double tmpd1 = newroot->branch_length, tmpd2 = 0.0;
		newroot->branch_length = 0.0;
		newroot->left = pup;
		newroot->up = newroot->right = NULL;
		while (pup != tree->root)
 		 {                       /* p -> pup -> tmp (tmp may be old root) */
			if (pup->left == p)
				pup->left = tmp;
			else
				pup->right = tmp;
			pup->up = p;
			tmpd2 = pup->branch_length;
			pup->branch_length = tmpd1;
			tmpd1 = tmpd2;
			p = pup;
			pup = tmp;
			tmp = tmp->up;
		 }
		/* p -> pup (=oldroot) */
		pup->left = NULL;
		pup->up = p;
		pup->branch_length = tmpd1;
	}
	tree->root = newroot;
	return newroot;
}

/*! \brief Validate a Newick subtree before constructing indexed node arrays.
 * Non-root internal nodes have exactly two children. The outer root accepts
 * two or three children, matching rooted and unrooted representations. Labels
 * are nonempty and lengths are finite numeric suffixes. Returns the leaf count.
 * This linear grammar pass prevents malformed polytomies from overflowing the
 * binary tree allocation. Reference: Semple and Steel (2003), Phylogenetics. */
static size_t
validate_newick_subtree (const char **cursor, bool root)
{
  size_t leaves = 0;
  if (**cursor == '(') {
    (*cursor)++;
    size_t children = 0;
    do {
      leaves += validate_newick_subtree (cursor, false);
      children++;
      if (**cursor != ',') break;
      (*cursor)++;
    } while (true);
    if (**cursor != ')' || children < 2 || children > (root ? 3U : 2U))
      biomc2_error ("Newick tree must be bifurcating, with an optional root trifurcation");
    (*cursor)++;
    while (**cursor && !strchr ("(),:;", **cursor)) (*cursor)++; /* optional internal label */
  }
  else {
    const char *label = *cursor;
    while (**cursor && !strchr ("(),:;", **cursor)) (*cursor)++;
    if (*cursor == label) biomc2_error ("empty Newick taxon label");
    leaves = 1;
  }
  if (**cursor == ':') {
    (*cursor)++;
    char *end;
    errno = 0;
    double length = strtod (*cursor, &end);
    if (end == *cursor || errno || !isfinite (length)) biomc2_error ("invalid Newick branch length");
    *cursor = end;
  }
  return leaves;
}

/*! \brief Count checked leaves and replace a root trifurcation by a zero edge.
 * Resolving the outer three-way split gives the historical binary internal
 * representation while preserving all original subtree labels and lengths. */
int
number_of_leaves_in_newick (char **string)
{
  size_t length = strlen (*string);
  if (!length || length > INT_MAX || **string != '(')
    biomc2_error ("invalid or empty Newick tree");
  const char *cursor = *string;
  size_t leaves = validate_newick_subtree (&cursor, true);
  if (*cursor == ';') cursor++;
  if (*cursor || leaves < 3 || leaves > INT_MAX / 2)
    biomc2_error ("invalid Newick tree or fewer than three taxa");
  if ((*string)[length - 1] == ';') (*string)[--length] = '\0';
  size_t first_comma = 0, root_end = 0;
  int depth = 0, root_commas = 0;
  for (size_t i = 0; i < length; i++) {
    if ((*string)[i] == '(') depth++;
    if ((*string)[i] == ')') {
      depth--;
      if (!depth) root_end = i;
    }
    if ((*string)[i] == ',' && depth == 1) {
      if (!root_commas) first_comma = i;
      root_commas++;
    }
  }
  if (root_commas == 2) {
    bool has_branches = strchr (*string, ':') != NULL;
    char *converted = biomc2_malloc (length + 8);
    size_t prefix = first_comma + 1;
    memcpy (converted, *string, prefix);
    converted[prefix++] = '(';
    size_t middle = root_end - first_comma - 1;
    memcpy (converted + prefix, *string + first_comma + 1, middle);
    prefix += middle;
    const char *new_edge = has_branches ? "):0.0" : ")";
    size_t edge_length = strlen (new_edge);
    memcpy (converted + prefix, new_edge, edge_length);
    prefix += edge_length;
    strcpy (converted + prefix, *string + root_end);
    free (*string);
    *string = converted;
  }
  return (int)leaves;
}

char *
nexus_tree_to_string (const nexus_tree tree)
{
  size_t size = 8 + (size_t)tree->nnodes * (tree->has_branches ? 330 : 4);
  for (int i=0; i < tree->nleaves; i++) size += strlen (tree->leaflist[i]->taxlabel);
  char *str = biomc2_malloc (size), *out = str;
  *out++ = '(';
  out = nexus_subtree_to_string (out, tree->root->left, tree->has_branches);
  *out++ = ',';
  out = nexus_subtree_to_string (out, tree->root, tree->has_branches);
  strcpy (out, ");");
  return str;
}

static char *
nexus_subtree_to_string (char *out, const nexus_node node, const bool has_branches)
{
  if (node->taxlabel) out += sprintf (out, "%s", node->taxlabel);
  else {
    *out++ = '(';
    out = nexus_subtree_to_string (out, node->left, has_branches);
    *out++ = ',';
    out = nexus_subtree_to_string (out, node->right, has_branches);
    *out++ = ')';
  }
  if (has_branches) out += sprintf (out, ": %.8f", node->branch_length);
  return out;
}

void
graphviz_file_nexus_tree (FILE * fout, char *label, const nexus_tree tree) 
{
 	int i;
 	fprintf (fout, "graph G {\n");
 	fprintf (fout, "  graph [ size=\"7,9\" page=\"8.5,11\" center=\"\" ]\n");
 	fprintf (fout, "  node  [ fontsize = \"8\" width=.08, hight=.08 ]\n");
 	fprintf (fout, "  edge  [ fontsize = \"6\" len=1.5 ]\n");
	for (i = 0; i < tree->nnodes; i++)
	 {
		if (tree->nodelist[i]->taxlabel)
			fprintf (fout,
							 "  %d\t[ label = \"%d\\n%s\" width=.16, hight=.16 ];\n",
							 tree->nodelist[i]->id, tree->nodelist[i]->id,
							 tree->nodelist[i]->taxlabel);
		if (tree->nodelist[i]->left)
			fprintf (fout, "  %d -- %d\t[ label = \"%f\" ];\n",
							 tree->nodelist[i]->id, tree->nodelist[i]->left->id,
							 tree->nodelist[i]->left->branch_length);
		if (tree->nodelist[i]->right)
			fprintf (fout, "  %d -- %d\t[ label = \"%f\" ];\n",
							 tree->nodelist[i]->id,
							 tree->nodelist[i]->right->id,
							 tree->nodelist[i]->right->branch_length);
	 }
	if (label)
		fprintf (fout, "  label =\"%s\";\n", label);
	fprintf (fout, "\n}\n");
	fflush (fout);
}

