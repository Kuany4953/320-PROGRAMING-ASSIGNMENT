import java.io.*;
import java.util.*;

/**
 * DNAAlign - A program to find the best alignment of two DNA sequences
 * using dynamic programming (Needleman-Wunsch style algorithm).
 *
 * <p>Usage: java DNAAlign input.txt</p>
 *
 * <p>APIs used:
 * <ul>
 *   <li>java.io.BufferedReader / FileReader - for reading input files</li>
 *   <li>java.util.Scanner - for parsing input tokens</li>
 *   <li>java.util.ArrayList - for building alignment strings during traceback</li>
 * </ul>
 * </p>
 *
 * @author [Your Name]
 * @author [Partner's Name]
 */
public class DNAAlign {

    /** Gap penalty constant δ. */
    private int delta;

    /**
     * 4x4 similarity (mismatch penalty) matrix indexed by nucleotide.
     * Index mapping: A=0, C=1, G=2, T=3
     */
    private int[][] simMatrix;

    /** The first DNA sequence. */
    private String s;

    /** The second DNA sequence. */
    private String t;

    /**
     * Constructs a DNAAlign instance by reading configuration from a file.
     *
     * @param filename path to the input file
     * @throws IOException if the file cannot be read
     */
    public DNAAlign(String filename) throws IOException {
        readInput(filename);
    }

    /**
     * Reads the input file and populates delta, simMatrix, s, and t.
     * Expected format: delta value, then 4x4 matrix rows, then two sequences.
     *
     * @param filename path to the input file
     * @throws IOException if the file cannot be read or is malformed
     */
    private void readInput(String filename) throws IOException {
        BufferedReader br = new BufferedReader(new FileReader(filename));
        Scanner sc = new Scanner(br);

        delta = sc.nextInt();

        simMatrix = new int[4][4];
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                simMatrix[i][j] = sc.nextInt();
            }
        }

        s = sc.next().toUpperCase();
        t = sc.next().toUpperCase();

        sc.close();
        br.close();
    }

    /**
     * Maps a nucleotide character to its index in the similarity matrix.
     *
     * @param c a nucleotide character: 'A', 'C', 'G', or 'T'
     * @return integer index 0-3, or -1 if unrecognized
     */
    private int nucleotideIndex(char c) {
        switch (c) {
            case 'A': return 0;
            case 'C': return 1;
            case 'G': return 2;
            case 'T': return 3;
            default:  return -1;
        }
    }

    /**
     * Returns the mismatch penalty for aligning nucleotide a with nucleotide b.
     * Returns 0 if they are the same (match), otherwise uses the similarity matrix.
     *
     * @param a first nucleotide character
     * @param b second nucleotide character
     * @return the penalty cost for aligning a with b
     */
    private int mismatchPenalty(char a, char b) {
        return simMatrix[nucleotideIndex(a)][nucleotideIndex(b)];
    }

    /**
     * Runs the dynamic programming algorithm to find the minimum edit distance
     * and fills the DP table. Also runs traceback to build the best alignment.
     *
     * <p>Algorithm: O(mn) time and space, where m = |s| and n = |t|.</p>
     * <p>
     * Recurrence:
     * <pre>
     *   dp[i][j] = min(
     *     dp[i-1][j-1] + penalty(s[i-1], t[j-1]),  // align characters
     *     dp[i-1][j]   + delta,                      // gap in t
     *     dp[i][j-1]   + delta                       // gap in s
     *   )
     * </pre>
     * </p>
     */
    public void align() {
        int m = s.length();
        int n = t.length();

        // dp[i][j] = min edit distance for s[0..i-1] aligned with t[0..j-1]
        int[][] dp = new int[m + 1][n + 1];

        // Base cases
        for (int i = 0; i <= m; i++) dp[i][0] = i * delta;
        for (int j = 0; j <= n; j++) dp[0][j] = j * delta;

        // Fill table
        for (int i = 1; i <= m; i++) {
            for (int j = 1; j <= n; j++) {
                int matchCost = dp[i-1][j-1] + mismatchPenalty(s.charAt(i-1), t.charAt(j-1));
                int gapT     = dp[i-1][j]   + delta;  // gap inserted in t
                int gapS     = dp[i][j-1]   + delta;  // gap inserted in s
                dp[i][j] = Math.min(matchCost, Math.min(gapT, gapS));
            }
        }

        int minEditDistance = dp[m][n];

        // Traceback to reconstruct alignment
        AlignmentResult result = traceback(dp, m, n);

        printResult(result, minEditDistance);
    }

    /**
     * Performs traceback on the filled DP table to reconstruct the best alignment.
     * Ties are broken by preferring: (1) diagonal (match/mismatch), (2) up (gap in t),
     * (3) left (gap in s).
     *
     * @param dp the filled DP table
     * @param m  length of sequence s
     * @param n  length of sequence t
     * @return an {@link AlignmentResult} containing the aligned rows and penalties
     */
    private AlignmentResult traceback(int[][] dp, int m, int n) {
        // Build alignment in reverse, then flip
        List<Character> row1    = new ArrayList<>();
        List<Character> row2    = new ArrayList<>();
        List<Integer>   penalty = new ArrayList<>();

        int i = m, j = n;
        while (i > 0 || j > 0) {
            if (i > 0 && j > 0) {
                int pen = mismatchPenalty(s.charAt(i-1), t.charAt(j-1));
                if (dp[i][j] == dp[i-1][j-1] + pen) {
                    // Diagonal: align s[i-1] with t[j-1]
                    row1.add(s.charAt(i-1));
                    row2.add(t.charAt(j-1));
                    penalty.add(pen);
                    i--; j--;
                } else if (dp[i][j] == dp[i-1][j] + delta) {
                    // Up: gap in t
                    row1.add(s.charAt(i-1));
                    row2.add('-');
                    penalty.add(delta);
                    i--;
                } else {
                    // Left: gap in s
                    row1.add('-');
                    row2.add(t.charAt(j-1));
                    penalty.add(delta);
                    j--;
                }
            } else if (i > 0) {
                // Only s remaining: gap in t
                row1.add(s.charAt(i-1));
                row2.add('-');
                penalty.add(delta);
                i--;
            } else {
                // Only t remaining: gap in s
                row1.add('-');
                row2.add(t.charAt(j-1));
                penalty.add(delta);
                j--;
            }
        }

        // Reverse the lists (built backwards)
        Collections.reverse(row1);
        Collections.reverse(row2);
        Collections.reverse(penalty);

        return new AlignmentResult(row1, row2, penalty);
    }

    /**
     * Prints the alignment result to standard output in the required format.
     *
     * @param result          the alignment containing both rows and penalties
     * @param minEditDistance the minimum edit distance achieved
     */
    private void printResult(AlignmentResult result, int minEditDistance) {
        System.out.println("The best alignment is\n");

        StringBuilder sb1  = new StringBuilder();
        StringBuilder sb2  = new StringBuilder();
        StringBuilder sbPen = new StringBuilder();

        for (int k = 0; k < result.row1.size(); k++) {
            sb1.append(result.row1.get(k));
            sb2.append(result.row2.get(k));
            sbPen.append(result.penalty.get(k));
            if (k < result.row1.size() - 1) {
                sb1.append(' ');
                sb2.append(' ');
                sbPen.append(' ');
            }
        }

        System.out.println(sb1);
        System.out.println(sb2);
        System.out.println(sbPen);
        System.out.println();
        System.out.println("with the minimum edit distance of " + minEditDistance + ".");
    }

    /**
     * Entry point. Reads the input file and runs the alignment algorithm.
     *
     * @param args command-line arguments; args[0] must be the input filename
     */
    public static void main(String[] args) {
        if (args.length < 1) {
            System.err.println("Usage: java DNAAlign <input_file>");
            System.exit(1);
        }
        try {
            DNAAlign aligner = new DNAAlign(args[0]);
            aligner.align();
        } catch (IOException e) {
            System.err.println("Error reading file: " + e.getMessage());
            System.exit(1);
        }
    }

    // -------------------------------------------------------------------------

    /**
     * A simple container for the two aligned sequence rows and their per-column
     * penalty values, as reconstructed by the traceback procedure.
     */
    private static class AlignmentResult {

        /** Characters of sequence s in the alignment (gaps represented as '-'). */
        final List<Character> row1;

        /** Characters of sequence t in the alignment (gaps represented as '-'). */
        final List<Character> row2;

        /** Per-column penalty values corresponding to each aligned position. */
        final List<Integer> penalty;

        /**
         * Constructs an AlignmentResult.
         *
         * @param row1    aligned characters from sequence s
         * @param row2    aligned characters from sequence t
         * @param penalty per-column penalty values
         */
        AlignmentResult(List<Character> row1, List<Character> row2, List<Integer> penalty) {
            this.row1    = row1;
            this.row2    = row2;
            this.penalty = penalty;
        }
    }
}
