/**
 * Copyright Copyright 2010-17 Simon Andrews
 *
 *    This file is part of FastQC.
 *
 *    FastQC is free software; you can redistribute it and/or modify
 *    it under the terms of the GNU General Public License as published by
 *    the Free Software Foundation; either version 3 of the License, or
 *    (at your option) any later version.
 *
 *    FastQC is distributed in the hope that it will be useful,
 *    but WITHOUT ANY WARRANTY; without even the implied warranty of
 *    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *    GNU General Public License for more details.
 *
 *    You should have received a copy of the GNU General Public License
 *    along with FastQC; if not, write to the Free Software
 *    Foundation, Inc., 51 Franklin St, Fifth Floor, Boston, MA  02110-1301  USA
 */
package uk.ac.babraham.FastQC.Modules;

import java.awt.BorderLayout;
import java.io.IOException;
import java.util.Locale;

import javax.swing.JLabel;
import javax.swing.JPanel;
import javax.swing.JScrollPane;
import javax.swing.JTable;
import javax.swing.table.AbstractTableModel;
import javax.swing.table.TableModel;
import javax.xml.stream.XMLStreamException;

import uk.ac.babraham.FastQC.Report.HTMLReportArchive;
import uk.ac.babraham.FastQC.Sequence.Sequence;
import uk.ac.babraham.FastQC.Sequence.QualityEncoding.PhredEncoding;

public class BasicStats extends AbstractQCModule {

	private String name = null;
	private long actualCount = 0;
	private int minLength = 0;
	private int maxLength = 0;
	private long totalBases = 0;
	// Count of each byte in the sequences, in 4 interleaved copies so that
	// consecutive bases don't wait on each other's increment (runs of the same
	// base would otherwise chain load-add-store on one slot). One increment per
	// base replaces 4 compare-and-adds; only G, A, T and C are read back.
	private long [] byteCounts = new long[4 * 256];
	private char lowestChar = 1000;
	private String fileType = null;
	private SequenceLengthDistribution lengthDist = null;
	
	public String description() {
		return "Calculates some basic statistics about the file";
	}
	
	public boolean ignoreFilteredSequences() {
		return false;
	}
	
	public void addLengthDistribution(SequenceLengthDistribution lengthDist) {
		this.lengthDist = lengthDist;
	}

	public JPanel getResultsPanel() {
		JPanel returnPanel = new JPanel();
		returnPanel.setLayout(new BorderLayout());
		returnPanel.add(new JLabel("Basic sequence stats",JLabel.CENTER),BorderLayout.NORTH);
		
		TableModel model = new ResultsTable();
		returnPanel.add(new JScrollPane(new JTable(model)),BorderLayout.CENTER);
		
		return returnPanel;
	
	}
	
	public void reset () {
		minLength = 0;
		maxLength = 0;
		byteCounts = new long[4 * 256];
	}

	public String name() {
		return "Basic Statistics";
	}
	
	public void setFileName (String name) {
		this.name = name;
		
		this.name = this.name.replaceFirst("stdin:", "");
	}

	public void processSequence(Sequence sequence) {

		if (name == null) setFileName(sequence.file().name());
				
		actualCount++;
		
		totalBases += sequence.length();
		
		if (fileType == null) {
			if (sequence.getColorspace() != null) {
				fileType = "Colorspace converted to bases";
			}
			else {
				fileType = "Conventional base calls";
			}
		}
		
		if (actualCount == 1) {
			minLength = sequence.length();
			maxLength = sequence.length();
		}
		else {
			if (sequence.length() < minLength) minLength = sequence.length();
			if (sequence.length() > maxLength) maxLength = sequence.length();
		}

		// Bases are random, so count them without branching on them
		byte [] seq = sequence.getSequenceBytes();
		long [] counts = byteCounts;
		for (int i=0;i<seq.length;i++) {
			++counts[(i & 3) << 8 | (seq[i] & 0xFF)];
		}
		
		byte [] qual = sequence.getQualityBytes();
		// Same idea for the minimum: Math.min is a JIT intrinsic, typically a cmov.
		// Bytes are signed: mask them to get the same char values as before
		int lowest = lowestChar;
		for (int i=0;i<qual.length;i++) {
			lowest = Math.min(lowest, qual[i] & 0xFF);
		}
		lowestChar = (char) lowest;
	}
	
	public boolean raisesError() {
		return false;
	}

	public boolean raisesWarning() {
		return false;
	}
	
	public boolean ignoreInReport () {
		return false;
	}
	
	/** Total count of a base byte, summed over the 4 interleaved copies. */
	private long count (char base) {
		return byteCounts[base] + byteCounts[256 + base] + byteCounts[512 + base] + byteCounts[768 + base];
	}

	public static String formatLength (long originalLength) {
		
		double length = originalLength;
		
		String unit = " bp";

		if (length >= 1000000000) {
			length /= 1000000000;
			unit = " Gbp";
		}

		else if (length >= 1000000) {
			length /= 1000000;
			unit = " Mbp";
		}
		else if (length >= 1000) {
			length /=1000;
			unit = " kbp";
		}

		
		String rawLength = ""+length;
		char [] chars = rawLength.toCharArray();
		
		int lastIndex = 0;
		
		// Go through until we find a dot (if there is one)
		for (int i=0;i<chars.length;i++) {
			lastIndex = i;
			if (chars[i] == '.') break;
		}
		
		// We keep the next char as well if they are non
		// zero numbers
		
		if (lastIndex+1 < chars.length && chars[lastIndex+1] != '0') {
			lastIndex+=1;
		}
		else if (lastIndex > 0 && chars[lastIndex] == '.') {
			lastIndex -= 1; // Lose the dot if its the last character
		}

		char [] finalChars = new char[lastIndex+1];
		for (int i=0;i<=lastIndex;i++) {
			finalChars[i] = chars[i];
		}
		
		return new String(finalChars)+unit;
	}


	public void makeReport(HTMLReportArchive report) throws XMLStreamException,IOException {
		super.writeTable(report, new ResultsTable());
	}

	@SuppressWarnings("serial")
	private class ResultsTable extends AbstractTableModel {
				
		private String [] rowNames = new String [] {
				"Filename",
				"File type",
				"Encoding",
				"Total Sequences",
				"Total Bases",
				"Sequence length",
				"Mean Length",
				"Median Length",
				"%GC",
		};		
		
		// Sequence - Count - Percentage
		public int getColumnCount() {
			return 2;
		}
	
		public int getRowCount() {
			return rowNames.length;
		}
	
		public Object getValueAt(int rowIndex, int columnIndex) {
			switch (columnIndex) {
				case 0: return rowNames[rowIndex];
				case 1:
					switch (rowIndex) {
					case 0 : return name;
					case 1 : return fileType;
					case 2 : return PhredEncoding.getFastQEncodingOffset(lowestChar);
					case 3 : return ""+actualCount;
					case 4 : return BasicStats.formatLength(totalBases);
					case 5 :
						if (minLength == maxLength) {
							return ""+minLength;
						}
						else {
							return minLength+"-"+maxLength;
						}
						
					case 6 :
						if (actualCount == 0) return "0.0";
						return String.format(Locale.ROOT, "%.1f", (double)totalBases/actualCount);
					case 7 :
						if (lengthDist == null) {
							return "NA";
						}
						else {
							return ""+lengthDist.medianLength();
						}
					case 8 : 
						long gCount = count('G'), cCount = count('C'), aCount = count('A'), tCount = count('T');
						if (aCount+tCount+gCount+cCount > 0) {
							return ""+(((gCount+cCount)*100)/(aCount+tCount+gCount+cCount));
						}
						else {
							return 0;
						}
					
					}
			}
			return null;
		}
		
		public String getColumnName (int columnIndex) {
			switch (columnIndex) {
				case 0: return "Measure";
				case 1: return "Value";
			}
			return null;
		}
		
		public Class<?> getColumnClass (int columnIndex) {
			switch (columnIndex) {
			case 0: return String.class;
			case 1: return String.class;
		}
		return null;
			
		}
	}
	

}
