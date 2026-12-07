/*
 * Utility functions for the NGS pipeline.
 */

class Utils {

    /**
     * Validate samplesheet columns.
     */
    static void validateSamplesheet(Map row, String mode) {
        def required = ['sample', 'fastq_1', 'fastq_2']
        if (mode == 'trio') {
            required += ['family_id', 'role']
        }
        required.each { col ->
            if (!row.containsKey(col) || !row[col]) {
                throw new Exception("Samplesheet missing required column: ${col}")
            }
        }
        if (mode == 'trio') {
            def valid_roles = ['proband', 'father', 'mother', 'sibling']
            if (!(row.role in valid_roles)) {
                throw new Exception("Invalid role '${row.role}'. Must be one of: ${valid_roles.join(', ')}")
            }
        }
    }

    /**
     * Format a file size in human-readable form.
     */
    static String formatFileSize(long bytes) {
        if (bytes < 1024) return "${bytes} B"
        def units = ['KB', 'MB', 'GB', 'TB']
        def unit = 0
        def size = bytes / 1024.0
        while (size >= 1024 && unit < units.size() - 1) {
            size /= 1024.0
            unit++
        }
        return String.format("%.1f %s", size, units[unit])
    }

    /**
     * Check if a file path looks like a FASTQ file.
     */
    static boolean isFastq(String path) {
        return path ==~ /.*\.(fastq|fq)(\.gz)?$/
    }

    /**
     * Check if a file path looks like a BAM file.
     */
    static boolean isBam(String path) {
        return path ==~ /.*\.bam$/
    }
}
