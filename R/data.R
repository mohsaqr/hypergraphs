# Bundled example data, shared with Nestimate (same .rda files, same
# provenance); bundled here so higher-order examples, inference, and
# tutorials run on real coded sequences.

#' Human-AI vibe coding interaction data in long format
#'
#' Coded interaction turns from 429 human-AI pair programming sessions
#' across 34 projects. The `human_long` data frame contains 10,796 human
#' turns from all 429 sessions. The `ai_long` data frame contains 8,551
#' AI turns from 428 of these sessions.
#'
#' The two data frames contain observations from shared sessions but use
#' different interaction coding schemes. Sequence models should therefore
#' be fitted separately for each role. An independent-group permutation
#' test would be inappropriate because it would ignore the paired nature
#' of the sessions and compare different sets of states.
#'
#' The data can be used to construct three types of higher-order
#' structures:
#'
#' - Memory networks: The ordered interaction codes form sequences.
#' - Hypergraphs: Each session defines a hyperedge connecting the
#'   interaction codes that co-occur within it, using
#'   [hypergraph_membership()].
#' - Simplicial complexes: A fitted memory network can be used to
#'   construct a pathway complex with [simplicial()] and
#'   `type = "pathway"`.
#'
#' @format Data frames in long format with 9 columns:
#' \describe{
#'   \item{message_id}{Integer. Turn index.}
#'   \item{project}{Character. Project identifier (Project_1 .. Project_34).}
#'   \item{session_id}{Character. Unique session hash.}
#'   \item{timestamp}{Integer. Unix timestamp for ordering.}
#'   \item{session_date}{Character. Date of the session (YYYY-MM-DD).}
#'   \item{code}{Character. Interaction code.}
#'   \item{cluster}{Character. High-level cluster: Directive, Evaluative,
#'     or Metacognitive (human codes); AI turns carry their own scheme.}
#'   \item{code_order}{Integer. Order of the code within the session.}
#'   \item{order_in_session}{Integer. Absolute turn order within the session.}
#' }
#'
#' @source Saqr, M. (2026). Human-AI vibe coding interaction study.
#'   \url{https://saqr.me/blog/2026/human-ai-interaction-cograph/}
#'
#' @examples
#' # the first 2,000 rows and 20 resamples keep the example short
#' turns <- head(human_long, 2000)
#' bs <- hg_bootstrap(turns, action = "code", actor = "session_id",
#'                    time = "timestamp", n_boot = 20, max_order = 2,
#'                    seed = 1)
#' hg_get(bs, order_min = 2, top = 6)
#'
#' @name long-data
#' @aliases ai_long
NULL

#' @rdname long-data
"human_long"

#' @rdname long-data
"ai_long"

#' ICSID arbitration tribunal membership
#'
#' Tribunal membership for 742 cases registered at the International Centre
#' for Settlement of Investment Disputes (ICSID) between 1974 and June 2023
#' for which all three tribunal members and the relevant dates are known.
#' Each case is represented by three rows, one for each tribunal seat.
#'
#' The data can be used to construct a temporal hypergraph in which
#' arbitrators are nodes and tribunals are hyperedges. Each tribunal is
#' active from its constitution to the conclusion of the case.
#' See [hypergraph_temporal()].
#'
#' @format A data frame with 2,226 rows and 10 columns:
#' \describe{
#'   \item{case}{ICSID case number, the hyperedge.}
#'   \item{seat}{`"president"`, `"arbitrator_1"` or `"arbitrator_2"`.}
#'   \item{arbitrator}{Name of the arbitrator holding the seat, the node.}
#'   \item{registered}{Date the case was registered.}
#'   \item{constituted}{Date the tribunal was constituted.}
#'   \item{concluded}{Date the case concluded; `NA` for a pending case, whose
#'     tribunal stays active through the end of observation (2023-06-15).}
#'   \item{is_concluded}{Whether the archive marks the case as concluded.}
#'   \item{economic_sector}{Economic sector of the dispute.}
#'   \item{subject}{Subject of the dispute.}
#'   \item{respondent}{Respondent state.}
#' }
#' @source Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs
#'   (ICSID dataset). Zenodo. \doi{10.5281/zenodo.8081513}, via the
#'   replication archive \doi{10.5281/zenodo.8081507}. License CC BY-NC 4.0.
#'   Built by `data-raw/legal_hypergraphs.R`.
#' @examples
#' head(icsid_tribunals[c("case", "seat", "arbitrator", "constituted",
#'                        "concluded")])
#' tribunals <- hypergraph_temporal(icsid_tribunals, node = "arbitrator",
#'                                  hyperedge = "case", start = "constituted",
#'                                  end = "concluded")
#' summary(tribunals)
"icsid_tribunals"

#' Decisions of the German Federal Constitutional Court
#'
#' The 3,618 decisions published in volumes 1 to 160 of the official
#' collection of the German Federal Constitutional Court (BVerfGE),
#' covering the years 1951 to 2022.
#'
#' The data provide the node table for the citation-block hypergraph
#' constructed from [gfcc_citations]. Each decision is included as a node
#' from its decision date, regardless of whether it is ever cited.
#'
#' @format A data frame with 3,618 rows and 5 columns:
#' \describe{
#'   \item{decision}{Decision key, `volume-page`.}
#'   \item{date}{Date of the decision.}
#'   \item{citation}{Official citation, e.g. `"BVerfGE 1, 1-3"`.}
#'   \item{type}{Decision type, `"Urteil"` or `"Beschluss"`; the empty
#'     string `""` for the 37 decisions the release leaves untyped.}
#'   \item{title}{Title of the decision, in German; `""` for the 6
#'     decisions released without one.}
#' }
#' @source Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs
#'   (GFCC dataset). Zenodo. \doi{10.5281/zenodo.8081511}, via the
#'   replication archive \doi{10.5281/zenodo.8081507}. License CC BY-NC 4.0.
#'   Built by `data-raw/legal_hypergraphs.R`.
#' @examples
#' head(gfcc_decisions[c("decision", "date", "citation", "type")])
"gfcc_decisions"

#' Citation blocks of the German Federal Constitutional Court
#'
#' Citations between the decisions in [gfcc_decisions], grouped into
#' citation blocks. A citation block is an uninterrupted sequence of cited
#' decisions within a single citing decision and represents a hyperedge.
#'
#' Each row represents one citation and includes the dates of both the
#' citing and cited decisions. Backward citations can be identified by
#' selecting rows for which `date_citing > date_cited`.
#'
#' @format A data frame with 77,284 rows and 5 columns:
#' \describe{
#'   \item{citing}{Key of the citing decision, the source of the block.}
#'   \item{cited}{Key of the cited decision, the node.}
#'   \item{block}{Citation block identifier, `citing:index`, the hyperedge.}
#'   \item{date_citing}{Date of the citing decision, the time of the block.}
#'   \item{date_cited}{Date of the cited decision.}
#' }
#' @source Coupette, C., Hartung, D., & Katz, D. M. (2024). Legal hypergraphs
#'   (GFCC dataset). Zenodo. \doi{10.5281/zenodo.8081511}, via the
#'   replication archive \doi{10.5281/zenodo.8081507}. License CC BY-NC 4.0.
#'   Built by `data-raw/legal_hypergraphs.R`.
#' @examples
#' head(gfcc_citations)
#' # the first 4,999 citations, which end with a whole citation block, keep
#' # the example short
#' citations <- head(gfcc_citations, 4999)
#' blocks <- hypergraph_temporal(citations, node = "cited",
#'                               hyperedge = "block", time = "date_citing",
#'                               nodes = gfcc_decisions, sparse = TRUE)
#' summary(blocks)
"gfcc_citations"

#' Simulated sequences with planted memory-dependent communities
#'
#' Simulated random walks from a process with four overlapping communities
#' whose structure can only be distinguished by accounting for memory.
#' The four communities are arranged in a ring. Each community contains
#' four actions and shares one action with each of its two neighboring
#' communities. The shared actions are `s1`, ..., `s4`. The remaining two
#' actions in community \eqn{k}, denoted by `p<k>_1` and `p<k>_2`, are
#' unique to that community.
#'
#' Each walk starts in a randomly selected community at a randomly selected
#' action within that community. At each step, the walk moves to another
#' randomly selected action in the current community. When the walk reaches
#' a shared action, it switches to the neighboring community with
#' probability 0.05.
#'
#' A first-order network represents both communities of a shared action
#' equally and cannot distinguish between them. A second-order state,
#' such as `"p1_1 -> s2"`, retains information about the preceding action
#' and therefore identifies the community from which the walk arrived.
#' The planted community memberships are provided in [ring_communities].
#'
#' @format A list of 200 character vectors, one walk each, 40 actions long,
#'   over the 12 actions `s1`-`s4` and `p1_1`-`p4_2`.
#' @source Simulated with seed 1 by `data-raw/ring_sequences.R`.
#' @seealso [hg_communities()] for recovering the four planted communities
#'   from the simulated sequences.
#' @examples
#' length(ring_sequences)
#' ring_hon <- hon(ring_sequences, max_order = 2L)
#' ring_hon
"ring_sequences"

#' Planted communities of the simulated ring sequences
#'
#' The true community memberships of all nodes with an unambiguous
#' community assignment in a second-order network constructed from
#' [ring_sequences].
#'
#' A second-order node of the form `"u -> v"` belongs to the community
#' containing both actions `u` and `v`. A first-order node representing
#' an action unique to one community, such as `"p1_1"`, belongs to that
#' community. First-order nodes representing shared actions, such as
#' `"s1"`, do not have a unique community membership and are therefore
#' excluded.
#'
#' @format A data frame with 56 rows (one per node) and 2 columns:
#' \describe{
#'   \item{node}{Character. A node label as [hon()] writes it.}
#'   \item{community}{Integer. The planted group, 1 to 4.}
#' }
#' @source Built with [ring_sequences] by `data-raw/ring_sequences.R`.
#' @examples
#' head(ring_communities)
#' table(ring_communities$community)
"ring_communities"

#' Simulated forum posts with second-order topic dependencies
#'
#' A simulated corpus of forum posts in which topic sequences follow a
#' second-order process. Each of 30 students writes 12 posts on one of
#' three topics: cooking, astronomy or gardening.
#'
#' Each post contains seven words sampled with replacement from the
#' vocabulary of its topic and one word from a common vocabulary shared
#' by all three topics (`night`, `today`, `week`, `friends`).
#'
#' The topics of each student's first two posts are selected at random.
#' Subsequent topics depend on the topics of the preceding two posts:
#' \itemize{
#'   \item If the preceding two topics differ, the remaining topic is
#'     selected with probability 0.8. Otherwise, a topic is selected at
#'     random.
#'   \item If the preceding two topics are identical, a topic is selected
#'     at random.
#' }
#' This dependence on the two preceding topics cannot be represented by
#' a first-order model of the topic sequence.
#'
#' @format A data frame with 360 rows (one per post) and 5 columns:
#' \describe{
#'   \item{post}{Character. The post identifier, `st01_t01` to `st30_t12`.}
#'   \item{student}{Character. The author, `st01` to `st30`.}
#'   \item{turn}{Integer. The position of the post among the author's
#'     posts, 1 to 12.}
#'   \item{topic}{Character. The topic drawn by the simulation.}
#'   \item{text}{Character. The text of the post, eight words.}
#' }
#' @source Simulated with seed 11 by `data-raw/forum_posts.R`.
#' @seealso [hg_sequences()] for converting a clustering of the posts
#'   into one topic sequence per student.
#' @examples
#' head(forum_posts)
#' forum_hg <- text_hypergraph(forum_posts, column = "text", id = "post")
#' forum_hg
"forum_posts"
